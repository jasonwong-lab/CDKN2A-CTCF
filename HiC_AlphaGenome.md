# Hi-C and AlphaGenome

Add these folders next to the existing ones. Do not replace `Figure_3/` or `README.md`. `Figure_3/` on this repository is the CTCF read-count script.

## Figure 3A, 3B, S5, S6

Open `Figure_3_S5_S6/CDKN2B_prediction_v2.ipynb` in Google Colab and run the cells from the top. The notebook asks for the AlphaGenome API key. It writes `figure_3A.pdf`, `figure_3B.pdf`, `figure_S5.pdf` and `figure_S6.pdf`.

## Figure 4A, 4B, S10

```bash
export CDKN2B_PROJECT=/path/to/analysis
bash processing/fanc_insulation.sh
python3 Figure_4A/figure_4A.py
Rscript Figure_4B/figure_4B.R
python3 Figure_S10/figure_S10.py
```

`CDKN2B_PROJECT` is the directory that contains `FAN-C/1.ImportFromJuicerNorm/*.hic`. Insulation tracks are written to `highRes/insulation_25kb/`.
