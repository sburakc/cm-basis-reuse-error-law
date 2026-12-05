# -*- coding: utf-8 -*-
"""meshes_3d.py — meshes of the plate (A), the plate with a flap (B) and the in-plane extension; mesh levels."""
import os
import numpy as np
import rwg3d as rw

LEVEL = {  # h_e: first cell at the fold edge; ny1: y cells per wavelength; h_far: first cell at the opposite edge; h_max: largest x cell
    1: dict(h_e=0.005, ny1=40, h_far=0.03, h_max=0.085, g=1.5),
    2: dict(h_e=0.0025, ny1=80, h_far=0.03, h_max=0.085, g=1.5),   # fold edge and y direction 2 times finer (aspect ratio <= 5); interior as in level 1
    3: dict(h_e=0.005, ny1=40, h_far=0.02, h_max=0.06, g=1.5),     # level 1 + finer interior and opposite edge (to separate the effect of the interior)
    0: dict(h_e=0.01, ny1=24, h_far=0.04, h_max=0.1, g=1.5),
    4: dict(h_e=0.005, ny1=80, h_far=0.03, h_max=0.085, g=1.5),    # mesh separation: level 1 + only the y direction 2 times finer
    6: dict(h_e=0.005, ny1=24, h_far=0.03, h_max=0.085, g=1.5),    # mesh separation: level 1 + coarse y direction (aspect ratio 8.3)
    8: dict(h_e=0.005, ny1=40, h_far=0.005, h_max=0.02, g=1.5),    # corner symmetry test: plate mesh at the same grading as the flap mesh
    9: dict(h_e=0.005, ny1=40, h_far=0.01, h_max=0.04, g=1.5),     # corner symmetry test: intermediate grading
    7: dict(h_e=0.01, ny1=80, h_far=0.03, h_max=0.085, g=1.5),     # mesh separation: y mesh of level 2 + edge cell 4 times coarser
}


def plate_node(Lx, Ly, level):
    d = LEVEL[level]
    xn = -Lx / 2 + rw.graded(Lx, d["h_far"], d["h_e"], d["h_max"], d["g"])
    ny = int(round(d["ny1"] * Ly))
    yn = np.linspace(-Ly / 2, Ly / 2, ny + 1)
    return xn, yn


def flap_node(Delta, level):
    d = LEVEL[level]
    if os.environ.get("FLAP_CELL"):                 # mesh sensitivity test only: n uniform cells along the flap
        return np.linspace(0.0, Delta, int(os.environ["FLAP_CELL"]) + 1)
    if os.environ.get("FLAP_HE"):                    # mesh sensitivity test only: first cell at both ends of the flap
        he = float(os.environ["FLAP_HE"])
        return rw.graded(Delta, he, he, 0.02, d["g"])
    return rw.graded(Delta, d["h_e"], d["h_e"], max(4 * d["h_e"], 0.02), d["g"])


def mesh_A(Lx, Ly, level):
    xn, yn = plate_node(Lx, Ly, level)
    V, T = rw.plate_mesh(xn, yn)
    return rw.Mesh(V, T), xn, yn


def mesh_B(Lx, Ly, level, Delta, gamma):
    xn, yn = plate_node(Lx, Ly, level)
    V, T = rw.plate_mesh(xn, yn)
    nt0 = len(T)
    sn = flap_node(Delta, level)
    V2, T2 = rw.flap_add(V, T, xn, yn, sn, gamma)
    return rw.Mesh(V2, T2, n_first=nt0), nt0, sn
