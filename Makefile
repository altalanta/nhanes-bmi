R=Rscript
all: analysis viz
analysis:
	$(R) scripts/nhanes_bmi_bodyfat_analysis.R
viz:
	$(R) scripts/make_visualization.R
