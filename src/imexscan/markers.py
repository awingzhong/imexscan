"""Marker HMM definitions and shared naming helpers for inovirus and DJR phages."""

import re

RAW_MARKERS = {
    # Inovirus (filamentous) markers
    "zot": ["core_Zot_IPR008900"],
    "rstA": ["core_RstA_IPR003491", "core_RstA_IPR008766"],
    "rstB": ["core_RstB_IPR010008", "CTX-_RstB_IPR009712"],
    "ace": ["core_Ace_IPR019670"],
    "g3p": ["CTX-_G3P_Self-built", "G2P-2", "G3P_IPR032014"],
    "g8p": ["CTX-_G8P_IPR008020"],
    "ctx": ["CTX+_CtxA_IPR001144", "CTX+_CtxB_IPR001835"],
    "g2p": ["G2P_IPR006516"],
    "g5p": ["G5P_IPR003512"],
    "rstR": ["core_RstR_IPR010982", "CTX-I_RstR_IPR021096"],
    "xaft": ["CTX-I_XafT_Self-built"],
    # DJR (double jelly-roll) major capsid: unambiguous anchor (no inovirus homolog)
    "djr_capsid": ["core_P2_IPR041377"],
    # DJR int-type signature: self-encoded integrase (not IMEX)
    "djr_int": ["int_Integrase_IPR050090", "int_Excisionase_Selfbuilt",
                "int_Repressor-Arc_IPR005569", "int_Repressor-LexA_IPR036286"],
    # DJR dif-type signature: Xer-co-opted (IMEX)
    "djr_dif": ["dif_P16_IPR010982", "dif_P15_IPR021077",
                "dif_Lys-P6_Selfbuilt", "dif_Lys-hypoHolin_Selfbuilt"],
    # DJR core: structural + lysis genes shared by dif- and int-type
    "djr_core": ["core_P9_IPR027417", "core_P12_IPR008766",
                 "core_endolysin-P5_PHA02564", "core_endolysin-peptidase_IPR039561",
                 "core_Lys-Holin3TM_IPR021497", "core_Lys-HolinGpk_Selfbuilt",
                 "core_Lys-h6_Selfbuilt"],
}

MARKER_KIND = {name: kind for kind, names in RAW_MARKERS.items() for name in names}

INOVIRUS_SIGNAL = {"zot", "rstA", "rstB", "ace", "g3p", "g8p", "ctx", "g2p", "g5p", "rstR", "xaft"}
DJR_CAPSID = "djr_capsid"
DJR_INT_SIGNAL = {"djr_int"}
DJR_KINDS = {"djr_capsid", "djr_int", "djr_dif", "djr_core"}


def gene_name(marker):
    m = re.sub(r"^(core|dif|int|CTX-I|CTX[-+])_", "", marker)
    m = re.sub(r"_(IPR\d+|Self-?built|PHA\d+)$", "", m)
    return {"G2P-2": "G3P"}.get(m, m)
