Pre-rerun (August 2026) accuracy tables, recovered from commit 26eee4e
(2026-08-04, "accuracy pilot: full 22-chr WGS + chip").

In this run BOTH cohorts were simulated from Brasa.dat (15/60/25, g=12) and
differed only in their Native American donors, carried in the `track` column:
  NAT     = Brazilian-like (31 HGDP donors)
  NATMXB  = Mexican-like   (31 HGDP + 25 MXB donors)
The joint reference panel, NAT_HOMOG and the YRI donor set were all rebuilt
after this run; see section 7 of the methods page. Kept so the rerun can be
compared with it directly (slides/make_rerun_figures.py, figure 3).
