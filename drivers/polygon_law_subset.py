# -*- coding: utf-8 -*-
"""polygon_law_subset.py — IDENTICAL to the preregistered law script polygon_law.py, only with a shorter Delta list (preregistration/polygon.md, PR-D1).  polygon_law.py is not changed.
Usage: python drivers/polygon_law_subset.py full|ell scale D1,D2,..."""
import sys
import polygon_law as by
by.DEL = [float(x) for x in sys.argv[3].split(",")]
by.run(None if sys.argv[1] == "full" else float(sys.argv[1]), float(sys.argv[2]))
