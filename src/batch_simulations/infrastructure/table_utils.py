#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 22 11:54:41 2026

@author: gianni
"""

import pandas as pd
from pathlib import Path
import logging
import datetime
from batch_simulations.domain.calibrator import CALIBRATOR_TYPES


def contains_ToO(table):
    return table.code.str.endswith('.T').any()

def check_calibrator_exceptions(exceptions):
    for exc in exceptions:
        if exc not in CALIBRATOR_TYPES:
            raise ValueError(f"invalid calibrator type '{exc}' given as exception")

def contains_hardcoded_calibrator(table,exceptions=None):
    if exceptions is None:
        exceptions = []
    check_calibrator_exceptions(exceptions)
    to_check = [c for c in CALIBRATOR_TYPES if c not in exceptions]
    for cal_type in to_check:
        if table.hardcoded_calibrators.astype("string").str.contains(cal_type,na=False).any():
            return True
    return False


class MasterTableStateUpdater:

    def __init__(self,up_to_date_sb_table):
        self.up_to_date_sb_table = up_to_date_sb_table

    def update_table(self,master_table):
        logging.info("going to generate updated master table")
        merged = self.merge_with_up_to_date_sb_table(master_table=master_table)
        merged = self.remove_missing(merged=merged)
        self.analyse_number_of_updates(merged=merged)
        for key in ("sb_state","sb_state_flag"):
            merged[key] = merged[f"{key}_updated"]
        return merged.drop(columns=["sb_state_updated", "sb_state_flag_updated"])

    def merge_with_up_to_date_sb_table(self,master_table):
        lookup = self.up_to_date_sb_table.data[["sb_uid", "sb_state", "sb_state_flag"]]
        return master_table.merge(lookup,on="sb_uid",how="left",
                                  suffixes=("", "_updated"), validate="one_to_one")

    @staticmethod
    def remove_missing(merged):
        missing = merged["sb_state_updated"].isna()
        missing_uids = merged.loc[missing, "sb_uid"].tolist()
        logging.info(f"{missing.sum()} SBs are missing in the up-to-date table:")
        logging.info(str(missing_uids))
        logging.info("these missing SBs will not be considered for state changes")
        return merged[~missing]

    @staticmethod
    def analyse_number_of_updates(merged):
        old_state = merged["sb_state"] + merged["sb_state_flag"].fillna("")
        updated_state = merged["sb_state_updated"] + merged["sb_state_flag_updated"].fillna("")
        was_updated = old_state != updated_state
        logging.info(f"updated {was_updated.sum()}/{len(old_state)} states")


class TableWriter:

    column_order = ["code",
                    "project_uid",
                    "sbname",
                    "sb_uid",
                    "p2g_account",
                    "sb_state",
                    "sb_state_flag",
                    "simulated_config",
                    "simulated_date",
                    "simulations",
                    "inspection_reasons",
                    "recommended_state",
                    #"should_be_Waiting",
                    "traceback_of_unexpected_error",
                    "note_to_AoD",
                    "query_calibrators",
                    "hardcoded_calibrators",
                    # "Phase",
                    # "Polarization",
                    # "Bandpass",
                    # "Amplitude",
                    # "Check",
                    # "DGC",
                    "HA_min",
                    "HA_max",
                    "HA_min_recommended",
                    "HA_max_recommended",
                    "HA_is_restricted",
                    "HA_min_DSA",
                    "HA_max_DSA",]
    column_order_lookup = {name:i for i,name in enumerate(column_order)}

    @staticmethod
    def export_dataframe_to_excel_autofit(df,filepath,freeze_panes=None,
                                          sheet_name="Sheet1",
                                          index=False,min_width=8,
                                          max_width=80,extra_padding=2,
                                          adjust_row_height=True):
        #written by ChatGPT
        with pd.ExcelWriter(filepath, engine="xlsxwriter") as writer:
            df.to_excel(writer, sheet_name=sheet_name, index=index)
            workbook = writer.book
            worksheet = writer.sheets[sheet_name]    
            wrap_format = workbook.add_format({"text_wrap": True})
            # Iterate over columns
            for col_idx, col_name in enumerate(df.columns):
                series = df[col_name].astype(str)
                max_len = len(str(col_name))  # include header
                for val in series:
                    if val:
                        lines = val.split("\n")
                        longest_line = max(len(line) for line in lines)
                        max_len = max(max_len, longest_line)
                # Clamp width
                width = min(max(max_len + extra_padding, min_width), max_width)    
                worksheet.set_column(first_col=col_idx, last_col=col_idx,
                                     width=width, cell_format=wrap_format)
            # Optionally adjust row heights for multiline text
            if adjust_row_height:
                for row_idx in range(len(df)):
                    max_lines = 1
                    for col in df.columns:
                        val = str(df.iloc[row_idx][col])
                        lines = val.count("\n") + 1
                        max_lines = max(max_lines, lines)
                    # Approximate row height (15 is default Excel row height)
                    #later changed to 14, seems to work better
                    worksheet.set_row(row=row_idx + 1, height=14 * max_lines)

    def sort_columns(self,columns):
        return sorted(columns, key=lambda x: self.column_order_lookup[x])

    def write_table_to_disk(self,dataframe,filename,columns=None,
                            rename_columns=None,output_dir="."):
        filepath = Path(output_dir) / filename
        if filepath.exists():
            logging.info(f"{filepath} already exists, I will make a backup")
            timestamp = str(datetime.datetime.now()).replace(" ","_")
            backup_filepath = filepath.with_stem(f"{filepath.stem}_backup_{timestamp}")
            filepath.rename(backup_filepath)
            logging.info(f"made a backup at {backup_filepath}")
        if columns is None:
            columns = self.sort_columns(dataframe.columns)
        out = dataframe[columns]
        if rename_columns is not None:
            out = out.rename(columns=rename_columns,errors="raise")
        if filepath.suffix == ".csv":
            out.to_csv(filepath,index=False)
        elif filepath.suffix == ".xlsx":
            freeze_panes = (1,2)
            self.export_dataframe_to_excel_autofit(
                     df=out, filepath=filepath,freeze_panes=freeze_panes)
        else:
            raise ValueError(f"invalid output file extension '{filepath.suffix}'")