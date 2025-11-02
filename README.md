# NHANES BMI vs DXA % Body Fat (2017–2018)

Design-correct analysis of BMI vs whole-body % body fat (DXA) using NHANES 2017–2018,
adults 20–59. Outputs: weighted correlations (overall/by sex) and %BF by BMI class
(means, 95% CIs, and 5th/50th/95th percentiles). Survey design uses MEC weights,
strata, and PSUs (Taylor linearization). Raw NHANES XPTs are NOT included.

## Reproduce
1) Place XPTs in `~/Downloads/nhanes_2017_2018_xpt/`:
   DEMO_J.XPT, BMX_J.XPT, DXX_J.XPT (optional: DXXAG_J.XPT)
2) `make all` (runs analysis then visualization)
