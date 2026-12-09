#!/usr/bin/env python3
"""onefield_window.py -- check SF09 of Stage 3 (revision 11): the window of couplings in which both constant-gap methods
(HS and KS), in the Feynman and the Landau gauge, with the self-consistent zeugon mass, give both Cooper gaps.
The window is 8 of the 12 points; it excludes (1.1, 0.05), (1.1, 0.1), (1.2, 0.1), (1.3, 0.1), where the zeugon's
repulsion keeps Delta_L at 0.  Grid kappa in {1.1, 1.2, 1.3, 1.4} x lam in {0.02, 0.05, 0.1}.  Uses the functions of onefield_superfluid.py."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from onefield_superfluid import selfcons_const, check, res
if __name__ == "__main__":
    win = []
    for kap in (1.1, 1.2, 1.3, 1.4):
        for lam in (0.02, 0.05, 0.1):
            good = True
            for landau in (False, True):
                for meth in ('HS', 'KS'):
                    r = selfcons_const(meth, kap, lam, landau, it=40); good &= r['dL'] > 1e-4 and r['dR'] > 1e-4
            win.append(((kap, lam), good))
    nb = [p for p, g in win if g]
    expect = [(1.1, 0.02), (1.2, 0.02), (1.2, 0.05), (1.3, 0.02), (1.3, 0.05), (1.4, 0.02), (1.4, 0.05), (1.4, 0.1)]
    check("SF09", nb == expect, "window (both gaps, HS and KS, both gauges): %s; excluded: %s" % (nb, [p for p, g in win if not g]))
    print("%d/%d checks PASS" % (sum(res), len(res)))
