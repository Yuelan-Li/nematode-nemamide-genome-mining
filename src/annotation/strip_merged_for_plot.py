#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import pandas as pd
import sys

if len(sys.argv) != 3:
    sys.exit("Usage: python3 strip_merged_for_plot.py <input_file> <output_file>")

input_file = sys.argv[1]
output_file = sys.argv[2]


df = pd.read_csv(input_file, sep="\t", header=None, dtype=str)


df = df.iloc[:, :-1]


df.to_csv(output_file, sep="\t", index=False, header=False)
