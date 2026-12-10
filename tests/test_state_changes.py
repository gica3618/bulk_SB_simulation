#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 17 18:39:38 2026

@author: gianni
"""


import batch_simulations.application.state_changes
from batch_simulations.application.state_changes import\
                                     ProTrackStateChangeWriter as Writer
from batch_simulations.infrastructure.sb_table import SBTable
from unittest.mock import MagicMock
import pandas as pd
import tempfile
from pathlib import Path
import pytest


sb_table_folder = Path("tests/input_tables")
sb_table_filepaths = {"12m":sb_table_folder / "configuration_lookup_table_cycle_13_20261120.csv",
                      "7m":sb_table_folder / "2026-11-20_schedBlockList_7M.csv"}
project_uid_lookup_filepath = sb_table_folder / "2026-11-20_projectList.csv"
sb_table_array_config_12m = "c43-5"


def test_update_master_table(monkeypatch):
    updated_master_table = pd.DataFrame({"code": ["2030.1.00002.S", "2034.1.00022.S"]})

    mock_updater = MagicMock()
    mock_updater.update_table.return_value = updated_master_table

    mock_updater_constructor = MagicMock(return_value=mock_updater)

    monkeypatch.setattr(
        batch_simulations.application.state_changes,
        "MasterTableStateUpdater",
        mock_updater_constructor)

    writer = Writer(campaign_name="test",master_table=None,
                    up_to_date_sb_table=None)

    mock_updater_constructor.assert_called_once_with(
        up_to_date_sb_table=None)

    pd.testing.assert_frame_equal(writer.master_table, updated_master_table)


class FakeWriter:
    is_ToO = Writer.is_ToO
    is_waiting_for_X = Writer.is_waiting_for_X
    is_waiting_for_calibrator = Writer.is_waiting_for_calibrator
    is_waiting_for_trigger = Writer.is_waiting_for_trigger
    is_ready = Writer.is_ready
    get_selection_for_setting_to_Ready = Writer.get_selection_for_setting_to_Ready
    ready_but_should_be_waiting = Writer.ready_but_should_be_waiting
    should_be_waitingforp2g = Writer.should_be_waitingforp2g
    waitingforcalibrator_no_state_recommended_not_ToO = Writer.waitingforcalibrator_no_state_recommended_not_ToO
    get_selection_for_setting_to_WaitingForP2G = Writer.get_selection_for_setting_to_WaitingForP2G
    update_master_table = Writer.update_master_table
    @staticmethod
    def analyse_number_of_updates(merged):
        return Writer.analyse_number_of_updates(merged)
    @staticmethod
    def remove_missing(merged):
        return Writer.remove_missing(merged)
    def __init__(self):
        #it's important to make a new table each time a new instance is created,
        #because inside some tests, the table is modified in-place
        self.up_to_date_sb_table = SBTable(input_filepaths=sb_table_filepaths,
                                           array_config_12m=sb_table_array_config_12m,
                                           project_uid_lookup_filepath=project_uid_lookup_filepath,
                                           SB_filter=None)


class TestProTrackStateChangeWriter_Selections:
    states_table = pd.DataFrame({"sb_state":["Ready",
                                             "Waiting",
                                             "Waiting",
                                             "Waiting"],
                                 "sb_state_flag":[pd.NA,
                                                  "ForCalibrator",
                                                  "ForP2G",
                                                  "ForTrigger"]})
    full_table = pd.DataFrame([{"sb_state":"Waiting",
                                "sb_state_flag":"ForCalibrator",
                                "recommended_state":"Ready"}])

    def test_is_ToO(self):
        fake_writer = FakeWriter()
        fake_writer.master_table = pd.DataFrame({"code":["2026.1.00123.S",
                                                         "2026.1.00123.T",
                                                         "2026.1.00147.P"]})
        is_ToO = fake_writer.is_ToO()
        assert list(is_ToO) == [False,True,False]

    def test_is_waiting_for_X(self):
        fake_writer = FakeWriter()
        fake_writer.master_table = self.states_table
        waiting_for_calibrator = fake_writer.is_waiting_for_X("ForCalibrator")
        assert list(waiting_for_calibrator) == [False,True,False,False]
        waiting_for_jao = fake_writer.is_waiting_for_X("ForJAO")
        assert list(waiting_for_jao) == [False,False,False,False]
        
    def test_is_waiting_for_calibrator(self):
        fake_writer = FakeWriter()
        fake_writer.master_table = self.states_table
        waiting_for_calibrator = fake_writer.is_waiting_for_calibrator()
        assert list(waiting_for_calibrator) == [False,True,False,False]

    def test_is_waiting_for_trigger(self):
        fake_writer = FakeWriter()
        fake_writer.master_table = self.states_table
        waiting_for_trigger = fake_writer.is_waiting_for_trigger()
        assert list(waiting_for_trigger) == [False,False,False,True]

    def test_is_ready(self):
        fake_writer = FakeWriter()
        fake_writer.master_table = self.states_table
        ready = fake_writer.is_ready()
        assert list(ready) == [True,False,False,False]

    @staticmethod
    def generate_row(template,**kwargs):
        out = template.copy()
        for key,value in kwargs.items():
            out[key] = value
        return out

    def test_get_selection_for_setting_to_Ready(self):
        fake_writer = FakeWriter()
        template = {"code":"2025.1.00001.S",
                    "sb_state":"Waiting",
                    "sb_state_flag":"ForCalibrator",
                    "recommended_state":"Ready",
                    "hardcoded_calibrators":pd.NA}
        already_ready = self.generate_row(template=template,sb_state="Ready",
                                          sb_state_flag="")
        waiting_JAO = self.generate_row(template=template,
                                        sb_state_flag="WaitingForJAO")
        recommend_waiting = self.generate_row(template=template,
                                              recommended_state="Waiting")
        recommend_waitingforp2g = self.generate_row(
                                     template=template,
                                     recommended_state="WaitingForP2G")
        fake_writer.master_table = pd.DataFrame([template,
                                                 already_ready,waiting_JAO,
                                                 recommend_waiting,
                                                 recommend_waitingforp2g])
        selection = fake_writer.get_selection_for_setting_to_Ready()
        assert list(selection) == [True,]+[False]*4

    def test_get_selection_for_setting_to_Ready_invalid(self):
        fake_writer = FakeWriter()
        invalid_data = [{"code":"2025.1.00001.S",
                         "sb_state":"Waiting",
                         "sb_state_flag":"ForCalibrator",
                         "recommended_state":"Ready",
                         "hardcoded_calibrators":"Bandpass (J1234-9876)"}]
        invalid_data.append(invalid_data[0].copy())
        invalid_data[1]["hardcoded_calibrators"] = pd.NA
        invalid_data[1]["code"] = "2026.1.00002.T"
        for inv_data in invalid_data:
            fake_writer.master_table = pd.DataFrame([inv_data])
            with pytest.raises(RuntimeError):
                fake_writer.get_selection_for_setting_to_Ready()

    def test_ready_but_should_be_waiting(self):
        fake_writer = FakeWriter()
        template = {"sb_state":"Ready",
                    "sb_state_flag":pd.NA,
                    "recommended_state":"Waiting"}
        recommend_ready = self.generate_row(template=template,
                                            recommended_state="Ready")
        is_already_waiting = self.generate_row(template=template,
                                               sb_state="Waiting")
        fake_writer.master_table = pd.DataFrame([template,
                                                 recommend_ready,
                                                 is_already_waiting])
        selection = fake_writer.ready_but_should_be_waiting()
        assert list(selection) == [True,]+[False]*2

    def test_should_be_waitingforp2g(self):
        fake_writer = FakeWriter()
        template = {"sb_state":"Ready",
                    "sb_state_flag":pd.NA,
                    "recommended_state":"WaitingForP2G"}
        waiting_for_cal = self.generate_row(template=template,
                                            sb_state="Waiting",
                                            sb_state_flag="ForCalibrator")
        waiting_for_trigger = self.generate_row(template=template,
                                            sb_state="Waiting",
                                            sb_state_flag="ForTrigger")
        recommend_waiting = self.generate_row(template=template,
                                              recommended_state="Waiting")
        waiting_for_jao = self.generate_row(template=template,
                                            sb_state="Waiting",
                                            sb_state_flag="ForJAO")
        fake_writer.master_table = pd.DataFrame([template,
                                                 waiting_for_cal,waiting_for_trigger,
                                                 recommend_waiting,waiting_for_jao])
        selection = fake_writer.should_be_waitingforp2g()
        assert list(selection) == [True]*3 + [False]*2

    def test_waitingforcalibrator_no_state_recommended_not_ToO(self):
        fake_writer = FakeWriter()
        template = {"code":"2026.1.00235.S",
                    "sb_state":"Waiting",
                    "sb_state_flag":"ForCalibrator",
                    "recommended_state":pd.NA}
        waiting_for_p2g = self.generate_row(template=template,
                                            sb_state_flag="ForP2G")
        ToO = self.generate_row(template=template,code="2026.1.00236.T")
        with_recommended_state = self.generate_row(template=template,
                                                  recommended_state="Waiting")
        fake_writer.master_table = pd.DataFrame([template,ToO,waiting_for_p2g,
                                                 with_recommended_state])
        selection = fake_writer.waitingforcalibrator_no_state_recommended_not_ToO()
        assert list(selection) == [True] + [False]*3

    # def test_get_selection_for_setting_to_WaitingForP2G_for_recommended_Waiting(self):
    #     #if recommendation is 'Waiting', then the transition should only happen
    #     #for SBs in Ready
    #     fake_writer = FakeWriter()
    #     template = {"code":"2025.1.00001.S",
    #                 "sb_state":"Ready",
    #                 "sb_state_flag":"",
    #                 "recommended_state":"Waiting"}
    #     #also ToOs should go to WaitingForP2G:
    #     ToO = self.generate_row(template=template,code="2013.1.01245.T")
    #     already_waiting_for_cal = self.generate_row(template=template,sb_state="Waiting",
    #                                                 sb_state_flag="ForCalibrator")
    #     already_waiting_for_p2g = self.generate_row(template=template,sb_state="Waiting",
    #                                                 sb_state_flag="ForP2G")
    #     ready_recommended = self.generate_row(template=template,recommended_state="Ready")
    #     waiting_forJAO = self.generate_row(template=template,sb_state="Waiting",
    #                                        sb_state_flag="WaitingForJAO")
    #     waiting_fortrigger = self.generate_row(template=template,sb_state="Waiting",
    #                                     sb_state_flag="WaitingForTrigger")
    #     combination = self.generate_row(template=template,sb_state="Waiting",
    #                                     sb_state_flag="ForCalibrator",
    #                                     recommended_state="Ready")
    #     fake_writer.master_table = pd.DataFrame([template,ToO,already_waiting_for_cal,
    #                                              already_waiting_for_p2g,
    #                                              ready_recommended,waiting_forJAO,
    #                                              waiting_fortrigger,combination])
    #     selection = fake_writer.get_selection_for_setting_to_WaitingForP2G()
    #     assert list(selection) == [True]*2 + [False]*6

    # def test_get_selection_for_setting_to_WaitingForP2G_for_recommended_WaitingForP2G(self):
    #     #if recommendation is 'WaitingForP2G', then the transition should happen from
    #     #Ready, WaitingForCalibrator and WaitingForTrigger
    #     fake_writer = FakeWriter()
    #     template = {"code":"2025.1.00001.S",
    #                 "sb_state":"Ready",
    #                 "sb_state_flag":"",
    #                 "recommended_state":"WaitingForP2G"}
    #     ToO = self.generate_row(template=template,code="2013.1.01245.T")
    #     waitingforcalibrator = self.generate_row(template=template,sb_state="Waiting",
    #                                              sb_state_flag="ForCalibrator")
    #     waitingfortrigger = self.generate_row(template=template,
    #                                           code="2013.1.01245.T",
    #                                           sb_state="Waiting",
    #                                           sb_state_flag="ForTrigger")
    #     waitingforp2g = self.generate_row(template=template,sb_state="Waiting",
    #                                       sb_state_flag="ForP2G")
    #     ready_recommended = self.generate_row(template=template,recommended_state="Ready")
    #     combination = self.generate_row(template=template,sb_state="Waiting",
    #                                     sb_state_flag="ForCalibrator",
    #                                     recommended_state="Ready")
    #     fake_writer.master_table = pd.DataFrame([template,ToO,waitingforcalibrator,
    #                                              waitingfortrigger,
    #                                              waitingforp2g,
    #                                              ready_recommended,
    #                                              combination])
    #     selection = fake_writer.get_selection_for_setting_to_WaitingForP2G()
    #     assert list(selection) == [True]*4 + [False]*3

    def test_get_selection_for_setting_to_WaitingForP2G(self):
        ready_but_should_be_waiting = pd.Series([True, False, False, True])
        should_be_waitingforp2g = pd.Series([False, True, False, True])
        waitingforcalibrator_no_state_recommended_not_ToO\
                                  = pd.Series([False, False, True, True])

        class FakeWriter():
            ready_but_should_be_waiting = lambda self: ready_but_should_be_waiting
            should_be_waitingforp2g = lambda self: should_be_waitingforp2g
            waitingforcalibrator_no_state_recommended_not_ToO\
                       = lambda self: waitingforcalibrator_no_state_recommended_not_ToO
            get_selection_for_setting_to_WaitingForP2G = Writer.get_selection_for_setting_to_WaitingForP2G
    
        fake = FakeWriter()
        selection = fake.get_selection_for_setting_to_WaitingForP2G()
        expected = pd.Series([True, True, True, True])
        pd.testing.assert_series_equal(selection, expected)


class TestProTrackStateChangeWriter_Writing:

    def test_get_table_base(self):
        class Fake:
            campaign_name = "test"
            get_table_base = Writer.get_table_base
        fake = Fake()
        state_change = {"targetState":"Waiting",
                        "targetSubstate":"ForJAO"}
        base = fake.get_table_base(state_change=state_change)
        expected_base = "set_to_WaitingForJAO_test"
        assert base == expected_base
        state_change = {"targetState":"Ready",
                        "targetSubstate":""}
        base = fake.get_table_base(state_change=state_change)
        expected_base = "set_to_Ready_test"
        assert base == expected_base

    def test_write_state_change_tables(self):
        fill = {"sb_uid": ["uid:1", "uid:2"],
                "sb_state": ["Ready", "Waiting"]}
        table = pd.DataFrame(fill,columns=Writer.out_columns)
        selection = table.sb_state == "Ready"
        state_change = {"selection":selection,
                        "targetState":"Waiting",
                        "targetSubstate":"ForJAO",
                        "comment":"test"}
        class Fake:
            campaign_name = "test"
            master_table = table
            get_table_base = Writer.get_table_base
            out_columns = Writer.out_columns
            write_state_change_tables = Writer.write_state_change_tables
            @staticmethod
            def write_ProTrack_csv(*args,**kwargs):
                return Writer.write_ProTrack_csv(*args,**kwargs)
        fake = Fake()
        base = fake.get_table_base(state_change=state_change)
        with tempfile.TemporaryDirectory() as tmpdirname:
            fake.write_state_change_tables(state_change=state_change,
                                           output_dir=tmpdirname)
            human_readable_filepath = tmpdirname / Path(f"{base}.csv")
            assert human_readable_filepath.exists()
            human_readable = pd.read_csv(human_readable_filepath)
            for column in fill.keys():
                assert column in table.columns
            for column in table.columns:
                if column in fill.keys():
                    assert (human_readable[column] == table[selection][column]).all()
                else:
                    assert human_readable[column].isna().all()
            PT_filepath = tmpdirname / Path(f"{base}_ProTrack.csv")
            assert PT_filepath.exists()
            PT = pd.read_csv(PT_filepath,header=None)
            for index,expected_value in zip((0,1,2,3),
                                            ("uid:1",state_change["targetState"],
                                             state_change["targetSubstate"],
                                             state_change["comment"])):
                assert PT.iloc[0,index] == expected_value
            assert not PT.isna().any(axis=None)

    def test_write_protrack_csv(self):
        with tempfile.TemporaryDirectory() as tmpdirname:
            filename = Path("test.csv")
            master_table_data = {"sb_uid": ['uid12345',]*4}
            table = pd.DataFrame(master_table_data)
            selection = [True,]*len(table)
            selection[0] = False
            targetState = "Waiting"
            targetSubstate = "ForJAO"
            comment = "Asterix"
            Writer.write_ProTrack_csv(
                  table=table,selection=selection,targetState=targetState,
                  targetSubstate=targetSubstate,comment=comment,
                  filename=filename,output_dir=tmpdirname)
            filepath = tmpdirname / filename
            assert filepath.exists()
            written = pd.read_csv(filepath,header=None)
            assert len(written.columns) == 4
            #I set one selection to False, so I know the expected length:
            assert len(written) == len(table)-1
            assert all(written.iloc[:,1]==targetState)
            assert all(written.iloc[:,2]==targetSubstate)
            assert all(written.iloc[:,3]==comment)

    def test_write_tables_for_ProTrack_state_changes(self):
        #just testing if this runs
        table = pd.DataFrame({"sb_uid":["uid:1","uid:2"],
                              "sb_state":["Ready","Waiting"]},
                             columns=Writer.out_columns)
        class Fake:
            out_columns = Writer.out_columns
            campaign_name = "test"
            master_table = table
            get_table_base = Writer.get_table_base
            write_state_change_tables = Writer.write_state_change_tables
            write_tables_for_ProTrack_state_changes = Writer.write_tables_for_ProTrack_state_changes
            def get_selection_for_setting_to_Ready(self):
                return table.sb_state == "Waiting"
            def get_selection_for_setting_to_WaitingForP2G(self):
                return table.sb_state == "Ready"
            @staticmethod
            def write_ProTrack_csv(*args,**kwargs):
                return Writer.write_ProTrack_csv(*args,**kwargs)
        fake = Fake()
        with tempfile.TemporaryDirectory() as tmpdirname:
            fake.write_tables_for_ProTrack_state_changes(output_dir=tmpdirname)