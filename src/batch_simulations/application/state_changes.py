#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Apr 17 18:39:16 2026

@author: gianni
"""

import pandas as pd
from pathlib import Path
from batch_simulations.infrastructure.table_utils\
                import TableWriter, MasterTableStateUpdater,\
                       contains_ToO,contains_hardcoded_calibrator


class ProTrackStateChangeWriter:
    #This is a separate class because to write the ProTrack states change files,
    #I want the most up-to-date states of the SBs, so I will use an SB table that is
    #downloaded just before writing the files for ProTrack
    #reason is that during simulations, states of SBs might change

    out_columns = ["code", "sbname", "sb_uid", "p2g_account", "sb_state",
                   "sb_state_flag", "hardcoded_calibrators", "note_to_AoD",
                   "simulations","recommended_state","HA_min", "HA_max",
                   "HA_min_recommended", "HA_max_recommended", "HA_min_DSA",
                   "HA_max_DSA"]

    def __init__(self,campaign_name,master_table,up_to_date_sb_table):
        self.campaign_name = campaign_name
        self.master_table = master_table
        self.up_to_date_sb_table = up_to_date_sb_table
        self.update_master_table()

    def update_master_table(self):
        state_updater = MasterTableStateUpdater(
                            up_to_date_sb_table=self.up_to_date_sb_table)
        self.master_table = state_updater.update_table( 
                                               master_table=self.master_table)

    def is_ToO(self):
        return self.master_table["code"].str.endswith(".T")

    def is_waiting_for_X(self,X):
        return ((self.master_table["sb_state"] == "Waiting")
               & (self.master_table["sb_state_flag"] == X))

    def is_waiting_for_calibrator(self):
        return self.is_waiting_for_X(X="ForCalibrator")

    def is_waiting_for_trigger(self):
        return self.is_waiting_for_X(X="ForTrigger")

    def is_ready(self):
        return self.master_table["sb_state"] == "Ready"

    def get_selection_for_setting_to_Ready(self):
        ready_recommended = self.master_table["recommended_state"] == "Ready"
        selection = self.is_waiting_for_calibrator() & ready_recommended
        if contains_hardcoded_calibrator(table=self.master_table[selection],
                                         exceptions=["Polarization"]):
            raise RuntimeError("SBs with hardcoded calibrators "
                               +"should not be put to Ready")
        if contains_ToO(table=self.master_table[selection]):
            raise RuntimeError("ToOs should not be put to Ready")
        return selection

    def ready_but_should_be_waiting(self):
        waiting_recommended = self.master_table["recommended_state"] == "Waiting"
        return self.is_ready() & waiting_recommended

    def should_be_waitingforp2g(self):
        eligible_for_waitingforp2g = (self.is_ready() | self.is_waiting_for_calibrator()
                                      | self.is_waiting_for_trigger())
        waitingforp2g_recommended = self.master_table["recommended_state"]=="WaitingForP2G"
        return waitingforp2g_recommended & eligible_for_waitingforp2g

    def waitingforcalibrator_no_state_recommended_not_ToO(self):
        #ToOs are the only SBs that are allowed to remain in WaitingForCalibrator
        no_recommended_state = self.master_table["recommended_state"].isna()
        return (no_recommended_state & self.is_waiting_for_calibrator() & ~self.is_ToO())

    def get_selection_for_setting_to_WaitingForP2G(self):
        return (self.ready_but_should_be_waiting() | self.should_be_waitingforp2g()
                | self.waitingforcalibrator_no_state_recommended_not_ToO())

    def get_table_base(self,state_change):
        return f"set_to_{state_change['targetState']+state_change['targetSubstate']}_{self.campaign_name}"

    def write_state_change_tables(self,state_change,output_dir="."):
        sc = state_change
        human_readable = self.master_table[sc["selection"]]
        base = self.get_table_base(state_change=state_change)
        writer = TableWriter()
        writer.write_table_to_disk(dataframe=human_readable,columns=self.out_columns,
                                   filename=f"{base}.csv",output_dir=output_dir)
        self.write_ProTrack_csv(table=self.master_table,
                                selection=sc["selection"],
                                targetState=sc["targetState"],
                                targetSubstate=sc["targetSubstate"],
                                comment=sc["comment"],
                                filename=f"{base}_ProTrack.csv",
                                output_dir=output_dir)

    @staticmethod
    def write_ProTrack_csv(table,selection,targetState,targetSubstate,comment,
                           filename,output_dir="."):
        out = pd.DataFrame({"sb_uid":table[selection]["sb_uid"]})
        out["targetState"] = targetState
        out["targetSubstate"] = targetSubstate
        out["comment"] = comment
        filepath = Path(output_dir) / filename
        out.to_csv(filepath,index=False,header=False)

    def write_tables_for_ProTrack_state_changes(self,output_dir="."):
        state_changes = [{"selection":self.get_selection_for_setting_to_Ready(),
                          "targetState":"Ready",
                          "targetSubstate":"",
                          "comment":"batch simulations: no issues, setting to Ready"},
                         {"selection":self.get_selection_for_setting_to_WaitingForP2G(),
                          "targetState":"Waiting",
                          "targetSubstate":"ForP2G",
                          "comment":"batch simulations: simulation failure"}]
        for sc in state_changes:
            self.write_state_change_tables(state_change=sc,output_dir=output_dir)