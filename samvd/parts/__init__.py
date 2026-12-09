"""Static parts library: backbones, elements, payloads, arms, immunology, enzymes.

Pure data and the small pure helpers that read it.  Nothing in this package imports from
the rest of samvd, so it can be read or edited without pulling in the gate, the designer
or the window.
"""

from .elements import (BACKBONES, BUILT_IN_IDS, CAPSIDS, CD3Z_LEN, COSTIM, DETARGET,
                       HINGES, IMMUNE_DETARGET, ITR_LEN, KINDS, KOZAK_SEQ, LIVER_DETARGET,
                       LIVER_PROMOTERS, MARKERS, MUSCLE_PROMOTERS, P2A_SEQ, POLYA,
                       PROMOTERS, SIGNAL_PEPTIDES, STOP_SEQ, UBIQUITOUS_PROMOTERS)
from .enzymes import RESTRICTION_SITES
from .immunology import (ANTIBODIES, CK_ACTIVE, CK_VERY_HIGH, COMPLEMENT_EVIDENCE,
                         CONCATEMER_RESTRICTION, IGG_HALF_LIFE_DAYS, RISK_ALLELES)
from .payloads import PAYLOADS, TARGET, epitope_window, region_map, region_of
from .programs import PROGRAMS, REGIMENS

__all__ = ["ANTIBODIES", "BACKBONES", "BUILT_IN_IDS", "CAPSIDS", "CD3Z_LEN", "CK_ACTIVE",
           "CK_VERY_HIGH", "COMPLEMENT_EVIDENCE", "CONCATEMER_RESTRICTION", "COSTIM",
           "DETARGET", "HINGES", "IGG_HALF_LIFE_DAYS", "IMMUNE_DETARGET", "ITR_LEN",
           "KINDS", "KOZAK_SEQ", "LIVER_DETARGET", "LIVER_PROMOTERS", "MARKERS",
           "MUSCLE_PROMOTERS", "P2A_SEQ", "PAYLOADS", "POLYA", "PROGRAMS", "PROMOTERS",
           "REGIMENS", "RESTRICTION_SITES", "RISK_ALLELES", "SIGNAL_PEPTIDES", "STOP_SEQ",
           "TARGET", "UBIQUITOUS_PROMOTERS", "epitope_window", "region_map", "region_of"]
