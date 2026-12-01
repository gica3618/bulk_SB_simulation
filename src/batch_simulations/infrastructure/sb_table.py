#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Mar  5 16:01:18 2026

@author: gianni
"""

import pandas as pd
import logging


class SBTable:

    input_columns = ["sb_uid", "code", "p2g_account", "sbname", "sb_state",
                     "sb_state_flag"]
    excluded_states_12m = ('FullyObserved','ObservingTimedOut')

    def __init__(self,input_filepaths,project_uid_lookup_filepath,
                 array_config_12m,SB_filter):
        self.input_filepaths = input_filepaths
        self.project_uid_lookup_filepath = project_uid_lookup_filepath
        self.array_config_12m = array_config_12m
        #self.exception_list_filepath = exception_list_filepath
        self.SB_filter = SB_filter
        self.read_input()
        self.read_project_uid_lookup()
        self.add_project_uids()
        self.check_data_consistency()

    def determine_12m_array_config_number(self):
        #assuming that the config is something like c43-2 or c43-10
        antennas,config_number = self.array_config_12m.split('-')
        if antennas != 'c43':
            raise ValueError(f"invalid antennas string: {antennas}")
        config_number = int(config_number)
        if config_number not in range(1,11):
            raise ValueError(f"invalid config number: {config_number}")
        return config_number

    def check_data_consistency(self):
        if self.data["sb_uid"].duplicated().any():
            raise ValueError("Duplicated sb_uid entries")
        empty_state = self.data.sb_state.isna()
        if empty_state.any():
            logging.info("data with empty state:")
            logging.info(self.data[empty_state])
            raise ValueError("empty SB state")

    def read_input(self):
        input_data_sets = []
        if self.input_filepaths["12m"] is not None:
            input_data_sets.append(self.read_12m_input())
        if self.input_filepaths["7m"] is not None:
            input_data_sets.append(self.read_7m_input())
        self.data = pd.concat(input_data_sets,ignore_index=True)
        logging.info(f"in total, {len(self.data)} input SBs")
        if self.SB_filter is not None:
            self.apply_SB_filter()
        # if self.exception_list_filepath is not None:
        #     self.apply_exception_list()

    def read_12m_input(self):
        filepath = self.input_filepaths["12m"]
        data = pd.read_csv(filepath)
        logging.info(f"a total of {len(data)} 12m SBs")
        array_config_number = self.determine_12m_array_config_number()
        array_selection = data[f"selected_c{array_config_number}"]
        data = data[array_selection]
        logging.info(f"after array selection, {len(data)} 12m SBs are left")
        state_selection = ~data['sb_state'].isin(self.excluded_states_12m)
        data = data[state_selection]
        logging.info(f"after filtering out SBs in {self.excluded_states_12m}, "
                     +f"{len(data)} 12m SBs are left")
        data = data[self.input_columns]
        return data

    def read_7m_input(self):
        filepath = self.input_filepaths["7m"]
        data = pd.read_csv(filepath)
        logging.info(f"a total of {len(data)} 7m SBs")
        column_rename_mapper = {"SB UID":"sb_uid",
                                "Project Code":"code",
                                "SB Name":"sbname",
                                "P2G":"p2g_account",
                                "State":"sb_state",
                                "SubState":"sb_state_flag",
                                }
        data.rename(mapper=column_rename_mapper,inplace=True,axis="columns")
        data = data[self.input_columns]
        return data

    def apply_SB_filter(self):
        self.data = self.data[self.data.apply(self.SB_filter, axis=1)]
        logging.info("after filtering with user-provided filter,"
                     +f" {len(self.data)} input SBs left")

    # def apply_exception_list(self):
    #     with open(self.exception_list_filepath) as f:
    #         columns = f.readline().lstrip("#").strip().split(",")
    #     exceptions = pd.read_csv(self.exception_list_filepath, comment="#",
    #                              names=columns, skiprows=1)
    #     self.data = self.data[~self.data.code.isin(exceptions["to_exclude"])]

    def read_project_uid_lookup(self):
        self.project_uid_lookup = pd.read_csv(self.project_uid_lookup_filepath)
        self.project_uid_lookup.rename(columns={'Project Code':'code',
                                                "Project UID":"project_uid"},
                                       inplace=True)

    def add_project_uids(self):
        self.data = self.data.merge(self.project_uid_lookup[['code', 'project_uid']],
                                    on='code', how='left', validate="many_to_one")
        if self.data.project_uid.isna().any():
            raise RuntimeError("incomplete project UID assignment")

    def get_number_of_12m_and_7m_SBs(self):
        is_7m = self.data.sbname.apply(lambda sbname: sbname.split("_")[-1]=="7M")
        number_of_7m_SBs = is_7m.sum()
        return {"12m":len(self.data)-number_of_7m_SBs,
                "7m":number_of_7m_SBs}