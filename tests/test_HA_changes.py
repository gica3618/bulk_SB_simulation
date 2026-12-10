#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 25 13:57:45 2026

@author: gianni
"""

import pandas as pd
import numpy as np
import pytest
import tempfile
from unittest.mock import MagicMock
from pathlib import Path
from types import SimpleNamespace
import xml.etree.ElementTree as ET
import batch_simulations.application.HA_changes
from batch_simulations.application.HA_changes import HAChangeWriter
from batch_simulations.infrastructure.table_utils import TableWriter


def test_update_master_table(monkeypatch):
    updated_master_table = pd.DataFrame({"code": ["2030.1.00002.S", "2034.1.00022.S"]})

    mock_updater = MagicMock()
    mock_updater.update_table.return_value = updated_master_table

    mock_updater_constructor = MagicMock(return_value=mock_updater)

    monkeypatch.setattr(
        batch_simulations.application.HA_changes,
        "MasterTableStateUpdater",
        mock_updater_constructor)

    writer = HAChangeWriter(campaign_name="test",master_table=None,
                            up_to_date_sb_table=None)

    mock_updater_constructor.assert_called_once_with(
        up_to_date_sb_table=None)

    pd.testing.assert_frame_equal(writer.master_table, updated_master_table)


test_cases = [#general case
              {"data":{"HA_min":-12, "HA_max":12,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Ready","sb_state":"Waiting",
                       "sb_state_flag":"ForCalibrator"},
               "should_be_selected":True},
              #no recommendation
              {"data":{"HA_min":-12, "HA_max":12,
                       "HA_min_recommended":pd.NA,"HA_max_recommended":pd.NA,
                       "recommended_state":"Ready","sb_state":"Ready",
                       "sb_state_flag":pd.NA},
               "should_be_selected":False},
              #no max recommendation
              {"data":{"HA_min":-12, "HA_max":12,
                       "HA_min_recommended":-2,"HA_max_recommended":pd.NA,
                       "recommended_state":"Ready","sb_state":"Ready",
                       "sb_state_flag":pd.NA},
               "should_be_selected":True},
              #no min recommendation
              {"data":{"HA_min":-12, "HA_max":12,
                       "HA_min_recommended":pd.NA,"HA_max_recommended":1.5,
                       "recommended_state":"Ready","sb_state":"Waiting",
                       "sb_state_flag":"ForCalibrator"},
               "should_be_selected":True},
              #no update needed
              {"data":{"HA_min":-2, "HA_max":2.25,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Ready","sb_state":"Waiting",
                       "sb_state_flag":"ForCalibrator"},
               "should_be_selected":False},
              #no update needed, very small difference
              {"data":{"HA_min":-2.00002, "HA_max":2.25000005,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Ready","sb_state":"Ready",
                       "sb_state_flag":pd.NA},
               "should_be_selected":False},
              #no min update needed
              {"data":{"HA_min":-2, "HA_max":12,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Ready","sb_state":"Ready",
                       "sb_state_flag":pd.NA},
               "should_be_selected":True},
              #no max update needed
              {"data":{"HA_min":-12, "HA_max":2.25,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Ready","sb_state":"Waiting",
                       "sb_state_flag":"ForCalibrator"},
               "should_be_selected":True},
              #not recommended for Ready
              {"data":{"HA_min":-12, "HA_max":2.25,
                       "HA_min_recommended":-2,"HA_max_recommended":2.25,
                       "recommended_state":"Waiting","sb_state":"Waiting",
                       "sb_state_flag":"ForCalibrator"},
               "should_be_selected":False},
              #currently WaitingForP2G
              {"data":{"HA_min":-12, "HA_max":12,
                       "HA_min_recommended":-2,"HA_max_recommended":2,
                       "recommended_state":"Ready","sb_state":"Waiting",
                       "sb_state_flag":"ForP2G"},
               "should_be_selected":False},
               #currently WaitingForTrigger
               {"data":{"HA_min":-12, "HA_max":12,
                        "HA_min_recommended":-2,"HA_max_recommended":2,
                        "recommended_state":"Ready","sb_state":"Waiting",
                        "sb_state_flag":"ForTrigger"},
               "should_be_selected":False}]

for test_case in test_cases:
    test_case["data"]["hardcoded_calibrators"] = pd.NA
    test_case["data"]["code"] = "2024.1.00002.S"

master_table = pd.DataFrame([c["data"] for c in test_cases],
                            columns=TableWriter.column_order)
project_uid = "uid:1"
master_table["project_uid"] = project_uid
#need unique SB UIDs because of merge with up_to_date_sb_table
master_table["sb_uid"] = [f"uid{i}" for i in range(len(master_table))]
campaign_name = "test"
up_to_date_sb_table = SimpleNamespace(data=master_table)


writer = HAChangeWriter(campaign_name=campaign_name,master_table=master_table,
                        up_to_date_sb_table=up_to_date_sb_table)
expected_selection = [c["should_be_selected"] for c in test_cases]

def test_HA_equal():
    assert HAChangeWriter.HA_equal(1.25,1.25)
    assert HAChangeWriter.HA_equal(-1.25,-1.250001)
    assert not HAChangeWriter.HA_equal(1.25,1.3)
    assert not HAChangeWriter.HA_equal(0,0.05)
    assert np.all(HAChangeWriter.HA_equal([0,-1.23,3.45],[0.0001,-1.23,3.450002]))

def test_get_selection_for_HA_updates():
    selection = writer.get_selection_for_HA_updates()
    assert list(selection) == expected_selection

def test_get_selection_for_HA_updates_invalid():
    test_data = [{"HA_min":-12, "HA_max":2.25,
                  "HA_min_recommended":-2,"HA_max_recommended":2.25,
                  "recommended_state":"Ready","sb_state":"Waiting",
                  "sb_state_flag":"ForCalibrator",
                  "hardcoded_calibrators":"Bandpass (J1475-9635)",
                  "code":"2024.1.00002.S","sb_uid":"uid"}]
    test_data.append(test_data[0].copy())
    test_data[1]["hardcoded_calibrators"] = pd.NA
    test_data[1]["code"] = "2024.1.00002.T"
    for data in test_data:
        master_table = pd.DataFrame([data])
        up_to_date_sb_table = SimpleNamespace(data=master_table)
        writer = HAChangeWriter(campaign_name=campaign_name,master_table=master_table,
                                up_to_date_sb_table=up_to_date_sb_table)
        with pytest.raises(RuntimeError):
            writer.get_selection_for_HA_updates()

def get_unique(element,key):
    out = element.findall(key)
    assert len(out) == 1
    return out[0]

def test_add_HA_limit_changes():
    kwargs = {"project_uid":"project12","sb_uid":"sb23"}
    with pytest.raises(RuntimeError):
        writer.add_HA_limit_changes(**kwargs,changes={})
    writer.initialise_xml()
    change_examples = [{"min":2.3,"max":4},
                       {"min":-1},
                       {"max":0.3}]
    for i,changes in enumerate(change_examples):
        writer.add_HA_limit_changes(**kwargs,changes=changes)
        edit_sb = writer.xml_root.findall("EditSB")
        assert len(edit_sb) == i+1
        edit_sb = edit_sb[i]
        assert edit_sb.get('projectuid') == kwargs["project_uid"]
        sb = get_unique(element=edit_sb, key="sb")
        assert sb.get("uid") == kwargs["sb_uid"]
        for lim in ("min","max"):
            limha = sb.findall(f"{lim}ha")
            if lim in changes:
                assert len(limha) == 1
                limha = limha[0]
                assert limha.get("angle") == str(changes[lim])
                assert limha.get("unit") == "h"
            else:
                assert len(limha) == 0

def check_xml(root):
    edit_sb = root.findall("EditSB")
    assert len(edit_sb) == 5
    for i,(e_sb,row) in enumerate(zip(edit_sb,master_table[expected_selection].itertuples())):
        assert e_sb.get("projectuid") == project_uid
        sb = get_unique(e_sb, "sb")
        assert sb.get("uid") == row.sb_uid
        if i == 0:
            minha = get_unique(sb, "minha")
            maxha = get_unique(sb, "maxha")
            assert minha.get("angle") == "-2"
            assert maxha.get("angle") == "2.25"
        elif i == 1:
            minha = get_unique(sb, "minha")
            assert minha.get("angle") == "-2"
            assert sb.find("maxha") is None
        elif i == 2:
            maxha = get_unique(sb, "maxha")
            assert sb.find("minha") is None
            assert maxha.get("angle") == "1.5"
        elif i == 3:
            maxha = get_unique(sb, "maxha")
            assert sb.find("minha") is None
            assert maxha.get("angle") == "2.25"
        elif i == 4:
            minha = get_unique(sb, "minha")
            assert minha.get("angle") == "-2"
            assert sb.find("maxha") is None

def test_apply_HA_changes():
    writer.initialise_xml()
    selection = writer.get_selection_for_HA_updates()
    writer.apply_HA_changes(selection=selection)
    check_xml(root=writer.xml_root)

def test_write_xml():
    writer.initialise_xml()
    selection = writer.get_selection_for_HA_updates()
    writer.apply_HA_changes(selection=selection)
    with tempfile.TemporaryDirectory() as tmpdir:
        writer.write_xml(output_dir=tmpdir)
        filename = Path(writer.get_output_base() + ".xml")
        filepath = tmpdir / filename
        tree = ET.parse(filepath)
        root = tree.getroot()
        check_xml(root=root)

def test_write_human_readable_table():
    selection = writer.get_selection_for_HA_updates()
    with tempfile.TemporaryDirectory() as tmpdir:
        writer.write_human_readable_table(selection=selection,output_dir=tmpdir)
        filename = Path(writer.get_output_base() + ".csv")
        filepath = tmpdir / filename
        written_table = pd.read_csv(filepath)
        written_table = written_table.replace({pd.NA: float("nan")}).reset_index(drop=True)
        expected_table = master_table[writer.human_readable_columns]
        expected_table = expected_table[expected_selection]\
                              .replace({pd.NA: float("nan")}).reset_index(drop=True)
        expected_table = expected_table.rename(
                            columns=HAChangeWriter.human_readable_rename_columns)
        pd.testing.assert_frame_equal(written_table,expected_table,
                                      check_like=True,check_dtype=False)

def test_write_HA_update_outputs():
    #just checking if it runs
    with tempfile.TemporaryDirectory() as tmpdir:
        writer.write_HA_update_outputs(output_dir=tmpdir)