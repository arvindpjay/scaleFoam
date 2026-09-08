#!/usr/bin/env python3
"""S-07 figure.

The analysis and the figure are one pass in post.py, which writes
s07_scale_conductivity.png and .pdf beside this file.  This wrapper exists so
the case carries the plot.py the case-folder standard asks for without a second
copy of the parsing code that would drift from it.
"""
import os
import runpy

os.chdir(os.path.dirname(os.path.abspath(__file__)))
runpy.run_path('post.py', run_name='__main__')
