#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 22 11:56:05 2026

@author: gianni
"""

from batch_simulations.infrastructure.table_utils import\
        contains_ToO,contains_hardcoded_calibrator,check_calibrator_exceptions,\
            TableWriter,MasterTableStateUpdater
from batch_simulations.infrastructure.sb_table import SBTable
import pandas as pd
import tempfile
from pathlib import Path
import pytest
import glob
from types import SimpleNamespace
import logging


def test_contains_ToO():
    table = pd.DataFrame({"code":["2026.1.00001.S",]*2+["2021.1.00002.T"]})
    assert contains_ToO(table)
    assert contains_ToO(table[[False,True,True]])
    assert not contains_ToO(table[[True,False,False]])
    assert not contains_ToO(table[[False,False,False]])

def test_check_calibrator_exceptions():
    check_calibrator_exceptions(["Bandpass"])
    check_calibrator_exceptions(["Bandpass","Phase"])
    for exc in [["Bandpasss"],["Phase","Phase2"]]:
        with pytest.raises(ValueError):
            check_calibrator_exceptions(exc)

hardcoded_calibrators = [pd.NA,"Polarization (J1233-4567)",
                         "Polarization (J1233+4567), Bandpass (J1233-4567)",
                         "Phase (J1233-4567)"]

def test_contains_hardcoded_calibrator():
    table = pd.DataFrame({"hardcoded_calibrators":hardcoded_calibrators})
    assert contains_hardcoded_calibrator(table=table)
    assert contains_hardcoded_calibrator(table=table[[False,True,False,False]])
    assert contains_hardcoded_calibrator(table=table[[False,False,True,False]])
    assert contains_hardcoded_calibrator(table=table[[False,False,False,True]])
    assert not contains_hardcoded_calibrator(
                    table[[True,False,False,False]])
    assert not contains_hardcoded_calibrator(
                    table[[False,False,False,False]])
    table = pd.DataFrame({"hardcoded_calibrators":[pd.NA]*3})
    assert not contains_hardcoded_calibrator(table=table)

def test_contains_hardcoded_calibrator_with_exception():
    table = pd.DataFrame({"hardcoded_calibrators":hardcoded_calibrators})
    assert contains_hardcoded_calibrator(table=table,exceptions=["Polarization"])
    assert contains_hardcoded_calibrator(table=table[[True,False,True,False]],
                                         exceptions=["Polarization"])
    assert contains_hardcoded_calibrator(table=table[[True,False,False,True]],
                                         exceptions=["Polarization"])
    assert not contains_hardcoded_calibrator(table=table[[True,True,False,False]],
                                             exceptions=["Polarization"])
    assert not contains_hardcoded_calibrator(
                    table=table[[False,False,False,False]],
                    exceptions=["Polarization"])


sb_table_folder = Path("tests/input_tables")
sb_table_filepaths = {"12m":sb_table_folder / "configuration_lookup_table_cycle_13_20261120.csv",
                      "7m":sb_table_folder / "2026-11-20_schedBlockList_7M.csv"}
project_uid_lookup_filepath = sb_table_folder / "2026-11-20_projectList.csv"
sb_table_array_config_12m = "c43-5"

class FakeUpdater():

    update_table = MasterTableStateUpdater.update_table
    merge_with_up_to_date_sb_table = MasterTableStateUpdater.merge_with_up_to_date_sb_table
    @staticmethod
    def remove_missing(merged):
        return MasterTableStateUpdater.remove_missing(merged)
    @staticmethod
    def analyse_number_of_updates(merged):
        return MasterTableStateUpdater.analyse_number_of_updates(merged)

    def __init__(self):
        #it's important to make a new table each time a new instance is created,
        #because inside some tests, the table is modified in-place
        self.up_to_date_sb_table = SBTable(input_filepaths=sb_table_filepaths,
                                           array_config_12m=sb_table_array_config_12m,
                                           project_uid_lookup_filepath=project_uid_lookup_filepath,
                                           SB_filter=None)

class TestMasterTableStateUpdater:

    def test_merge_with_up_to_date_sb_table(self):
        fake_updater = FakeUpdater()
        master_table = fake_updater.up_to_date_sb_table.data.copy()
        master_table = master_table.iloc[::-1]
        master_table.reset_index(drop=True,inplace=True)
        master_table.sb_state = "Waiting"
        master_table.sb_state_flag = "ForCalibrator"
        merged = fake_updater.merge_with_up_to_date_sb_table(master_table=master_table)
        assert (merged["sb_state"]==master_table["sb_state"]).all()
        expected_updated_states = fake_updater.up_to_date_sb_table.data["sb_state"]\
                                   .iloc[::-1].reset_index(drop=True)
        assert (merged["sb_state_updated"]==expected_updated_states).all()
        assert not master_table["sb_state_flag"].isna().all()
        assert (merged["sb_state_flag"]
                ==master_table["sb_state_flag"]).all()
        expected_updated_state_flags\
                  = fake_updater.up_to_date_sb_table.data["sb_state_flag"]\
                      .iloc[::-1].reset_index(drop=True).fillna("")
        assert (merged["sb_state_flag_updated"].fillna("")
                ==expected_updated_state_flags).all()

    def test_merge_duplicated_uids(self):
        fake_updater = FakeUpdater()
        master_table = fake_updater.up_to_date_sb_table.data.copy()
        fake_updater.up_to_date_sb_table.data.at[1,"sb_uid"]\
                      = fake_updater.up_to_date_sb_table.data.at[0,"sb_uid"]
        with pytest.raises(ValueError):
            fake_updater.merge_with_up_to_date_sb_table(master_table=master_table)

    def test_merge_missing(self):
        fake_updater = FakeUpdater()
        master_table = fake_updater.up_to_date_sb_table.data.copy()
        uid = master_table.sb_uid[0]
        uid_index = fake_updater.up_to_date_sb_table.data.index[
                      fake_updater.up_to_date_sb_table.data['sb_uid'] == uid]
        assert len(uid_index) == 1
        fake_updater.up_to_date_sb_table.data.drop(uid_index,inplace=True)
        merged = fake_updater.merge_with_up_to_date_sb_table(master_table=master_table)
        assert merged.sb_state_updated.isna()[0]
        assert not merged.sb_state_updated[1:].isna().any()

    def test_remove_missing(self):
        up_to_date_sb_table = SimpleNamespace(data=pd.DataFrame({"sb_state":["Ready","Waiting"],
                                                                 "sb_state_flag":[pd.NA,"ForCalibrator"],
                                                                 "sb_uid":["uid:1","uid:2"]}))
        master_table = pd.DataFrame({"sb_state":["Ready","Waiting","Ready"],
                                     "sb_state_flag":[pd.NA,"ForCalibrator",pd.NA],
                                     "sb_uid":["uid:1","uid:2","uid:3"]})
        fake_updater = FakeUpdater()
        fake_updater.up_to_date_sb_table = up_to_date_sb_table
        merged = fake_updater.merge_with_up_to_date_sb_table(master_table=master_table)
        assert merged[merged["sb_uid"]=="uid:3"]["sb_state_updated"].isna().all()
        missing_removed = fake_updater.remove_missing(merged)
        assert len(missing_removed) == 2
        assert "uid:3" not in missing_removed.sb_uid

    def test_analyse_number_of_updates(self,caplog):
        merged = pd.DataFrame({"sb_state":["Ready","Ready","Waiting","Waiting","Waiting"],
                               "sb_state_flag":[pd.NA,pd.NA,"ForJAO","ForJAO","ForP2G"],
                               "sb_state_updated":["Ready","FullyObserved","Ready","Waiting","Waiting"],
                               "sb_state_flag_updated":[pd.NA,pd.NA,pd.NA,"ForJAO","ForCalibrator"]})
        with caplog.at_level(logging.INFO):
            MasterTableStateUpdater.analyse_number_of_updates(merged=merged)
        messages = [record.getMessage() for record in caplog.records]
        assert messages == ["updated 3/5 states"]

    def test_update_master_table(self):
        fake_updater = FakeUpdater()
        master_table = fake_updater.up_to_date_sb_table.data.copy()
        master_table.sb_state = "Waiting"
        master_table.sb_state_flag = "ForCalibrator"
        updated = fake_updater.update_table(master_table=master_table)
        for key in ("sb_state_updated","sb_state_flag_updated"):
            assert key not in updated.columns
        for key in ("sb_state","sb_state_flag"):
            assert not updated[key].isna().all()
            assert (updated[key].fillna("")
                     == fake_updater.up_to_date_sb_table.data[key].fillna("")).all()


class TestTableWriter:

    data = {'code': ['2025.1.00001.S', '2023.1.00123.S'],
            'p2g_account': ["baggio", "baresi"]}
    dataframe = pd.DataFrame(data)

    def test_sort_columns(self):
        writer = TableWriter()
        input_columns = ["sb_uid","code","HA_min","query_calibrators"]
        expected_output_columns = ["code","sb_uid","query_calibrators","HA_min"]
        output_columns = writer.sort_columns(input_columns)
        assert output_columns == expected_output_columns

    def test_write_table_to_disk(self):
        writer = TableWriter()
        with tempfile.TemporaryDirectory() as tmpdirname:
            for extension in ("csv","xlsx"):
                filename = Path(f"test.{extension}")
                writer.write_table_to_disk(dataframe=self.dataframe,filename=filename,
                                           output_dir=tmpdirname)
                assert (tmpdirname/filename).exists()
            filename = Path("test.pdf")
            with pytest.raises(ValueError):
                writer.write_table_to_disk(dataframe=self.dataframe,filename=filename,
                                           output_dir=tmpdirname)

    @pytest.mark.parametrize("extension",["xlsx","csv"])
    def test_write_table_to_disk_overwrite(self,extension):
        writer = TableWriter()
        with tempfile.TemporaryDirectory() as tmpdirname:
            filename = Path(f"test.{extension}")
            filepath = tmpdirname / filename
            filepath.touch()
            writer.write_table_to_disk(dataframe=self.dataframe,filename=filename,
                                       output_dir=tmpdirname)
            backup_filepath = filepath.with_stem(f"{filename.stem}_backup*")
            assert len(glob.glob(str(backup_filepath))) == 1

    @pytest.mark.parametrize("extension",["xlsx","csv"])
    def test_write_table_columns(self,extension):
        writer = TableWriter()
        columns = ["p2g_account","code"]
        invalid_columns = ["asterix","underlix"]
        with tempfile.TemporaryDirectory() as tmpdirname:
            filename = Path(f"test.{extension}")
            kwargs = {"dataframe":self.dataframe,"filename":filename,
                      "output_dir":tmpdirname}
            writer.write_table_to_disk(**kwargs,columns=columns)
            filepath = tmpdirname/filename
            assert filepath.exists()
            if extension == "csv":
                read = pd.read_csv(filepath)
            else:
                assert extension == "xlsx"
                read = pd.read_excel(filepath)
            assert all(columns == read.columns)
            with pytest.raises(KeyError):
                writer.write_table_to_disk(**kwargs,columns=invalid_columns)

    @pytest.mark.parametrize("extension",["xlsx","csv"])
    def test_write_table_to_disk_rename(self,extension):
        writer = TableWriter()
        rename_columns = {"code":"the_matrix","p2g_account":"the_account"}
        invalid_rename_columns = {"coded":"rassel"}
        with tempfile.TemporaryDirectory() as tmpdirname:
            filename = Path(f"test.{extension}")
            kwargs = {"dataframe":self.dataframe,"filename":filename,
                      "output_dir":tmpdirname}
            writer.write_table_to_disk(**kwargs,
                                       rename_columns=rename_columns)
            filepath = tmpdirname/filename
            assert filepath.exists()
            if extension == "csv":
                read = pd.read_csv(filepath)
            else:
                assert extension == "xlsx"
                read = pd.read_excel(filepath)
            for old,new in rename_columns.items():
                assert old not in read.columns
                assert new in read.columns
            with pytest.raises(KeyError):
                writer.write_table_to_disk(
                       **kwargs,rename_columns=invalid_rename_columns)