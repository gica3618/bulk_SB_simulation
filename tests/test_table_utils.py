#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Apr 22 11:56:05 2026

@author: gianni
"""

from batch_simulations.infrastructure.table_utils import\
        TableWriter,contains_ToO,contains_hardcoded_calibrator,check_calibrator_exceptions
import pandas as pd
import tempfile
from pathlib import Path
import pytest
import glob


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
    table = pd.DataFrame({"hardcoded_calibrators":hardcoded_calibrators})
    assert contains_hardcoded_calibrator(table=table)
    assert contains_hardcoded_calibrator(table=table[[False,True,False,False]])
    assert contains_hardcoded_calibrator(table=table[[False,False,True,False]])
    assert contains_hardcoded_calibrator(table=table[[False,False,False,True]])
    assert not contains_hardcoded_calibrator(
                    table[[True,False,False,False]])
    assert not contains_hardcoded_calibrator(
                    table[[False,False,False,False]])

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

    def test_write_table_to_disk_overwrite(self):
        writer = TableWriter()
        with tempfile.TemporaryDirectory() as tmpdirname:
            for extension in ("csv","xlsx"):
                filename = Path(f"test.{extension}")
                filepath = tmpdirname / filename
                filepath.touch()
                writer.write_table_to_disk(dataframe=self.dataframe,filename=filename,
                                           output_dir=tmpdirname)
                backup_filepath = filepath.with_stem(f"{filename.stem}_backup*")
                assert len(glob.glob(str(backup_filepath))) == 1

    def test_write_table_to_disk_rename(self):
        writer = TableWriter()
        rename_columns = {"code":"the_matrix","p2g_account":"the_account"}
        invalid_rename_columns = {"coded":"rassel"}
        with tempfile.TemporaryDirectory() as tmpdirname:
            for extension in ("csv","xlsx"):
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