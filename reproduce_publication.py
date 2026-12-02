#!/usr/bin/env python3
"""Rebuild the manuscript CSV tables, TeX tables and 13 publication figures.
Requires NumPy, SciPy, pandas and Matplotlib; frozen data already included.
"""
from pathlib import Path
import subprocess,sys
r=Path(__file__).resolve().parent
for name in ('export_publication_data.py','make_publication_tables.py','make_publication_figures.py'):
    print('Executing',name,flush=True)
    subprocess.run([sys.executable,str(r/'numerics'/name)],cwd=r,check=True)
print('Done. See numerics/tables/, manuscript/tables/ and manuscript/figures/.')
