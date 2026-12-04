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

    # def update_master_table(self):
    #     logging.info("ProTrackWriter: going to update master table")
    #     merged = self.merge_with_up_to_date_sb_table()
    #     merged = self.remove_missing(merged=merged)
    #     self.analyse_number_of_updates(merged=merged)
    #     for key in ("sb_state","sb_state_flag"):
    #         merged[key] = merged[f"{key}_updated"]
    #     self.master_table = merged.drop(columns=["sb_state_updated", "sb_state_flag_updated"])

    # def merge_with_up_to_date_sb_table(self):
    #     lookup = self.up_to_date_sb_table.data[["sb_uid", "sb_state", "sb_state_flag"]]
    #     return self.master_table.merge(lookup,on="sb_uid",how="left",
    #                                    suffixes=("", "_updated"), validate="one_to_one")

    # @staticmethod
    # def remove_missing(merged):
    #     missing = merged["sb_state_updated"].isna()
    #     missing_uids = merged.loc[missing, "sb_uid"].tolist()
    #     logging.info(f"{missing.sum()} SBs are missing in the up-to-date table:")
    #     logging.info(str(missing_uids))
    #     logging.info("these missing SBs will not be considered for state changes")
    #     return merged[~missing]

    # @staticmethod
    # def analyse_number_of_updates(merged):
    #     old_state = merged["sb_state"] + merged["sb_state_flag"].fillna("")
    #     updated_state = merged["sb_state_updated"] + merged["sb_state_flag_updated"].fillna("")
    #     was_updated = old_state != updated_state
    #     logging.info(f"updated {was_updated.sum()}/{len(old_state)} states")

    # def analyse_state_updates(self,merged):
    #     self.check_missing_sb_state(merged=merged)
    #     self.analyse_number_of_updates(merged=merged)

    # def get_current_state(self,sb_uid):
    #     matches = self.sb_table.data[self.sb_table.data["sb_uid"] == sb_uid]
    #     if len(matches) == 0:
    #         logging.warning(f"Could not find entry for SB UID {sb_uid} in the up-to-date SB table")
    #         return None
    #     elif len(matches) == 1:
    #         return matches.iloc[0]["sb_state"], matches.iloc[0]["sb_state_flag"]
    #     else:
    #         raise ValueError(f"Expected 0 or 1 match for SB UID {sb_uid}, found {len(matches)}")

    # def create_updated_master_table(self):
    #     #attention: what should I do if the sb_table does not contain a specific
    #     #sb anymore? at least raise a Warning, no?
    #     new_rows = []
    #     for row in self.itertuples(index=False):
    #         row_dict = row._asdict()
    #         sb_uid = row_dict["sb_uid"]
    #         current_state = self.get_current_state(sb_uid=sb_uid)
    #         if current_state is None:
    #             if self.fail_on_missing_SBs:
    #                 raise RuntimeError("SB UID {sb_uid} missing in the up-to-date table, exiting")
    #             else:
    #                 logging.warning("SB UID {sb_uid} missing in the up-to-date table, will ignore SB")
    #         else:
    #             row_dict["sb_state"] = current_state[0]
    #             row_dict["sb_state_flag"] = current_state[1]
    #             new_rows.append(row_dict)
    #     self.updated_master_table = pd.DataFrame(new_rows)

    # def get_ToO_selection(self):
    #     return self.master_table.code.str.endswith('.T')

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

    def get_selection_for_setting_to_WaitingForP2G(self):
        return self.ready_but_should_be_waiting() | self.should_be_waitingforp2g()

    def get_table_base(self,state_change):
        return f"set_to_{state_change['targetState']+state_change['targetSubstate']}_{self.campaign_name}"

    def write_state_change_tables(self,state_change,output_dir="."):
        sc = state_change
        human_readable = self.master_table[sc["selection"]]
        writer = TableWriter()
        base = self.get_table_base(state_change=state_change)
        writer.write_table_to_disk(dataframe=human_readable,filename=f"{base}.csv",
                                   output_dir=output_dir)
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