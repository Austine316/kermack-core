# Generative model of COVID-19 incidence curves

Score-based (denoising diffusion) model of 64-day windows of y = log(1 + 7-day mean of daily new
confirmed cases), for countries and US states. The trained model is in `model/` and is used by
the sampler in `src/generative.js`; you only need these scripts to retrain or re-evaluate it.

Plain NumPy with `autograd`, CPU only, so the sampler in JavaScript repeats the same arithmetic.

```bash
pip install -r generative/requirements.txt
python generative/train.py                 # downloads the JHU CSSE data, prepares windows, trains (about 11 min)
python generative/train.py 24000 resume    # second phase with a lower learning rate
python generative/export_eval.py           # evaluates on held-out regions, writes model/covid19_jhu_ddpm.json
```

Regions, not windows, are split into training and held-out sets, so the evaluation is on places the
model never saw. The data (about 20 MB) are downloaded into `generative/data/` on the first run; if
the download is blocked, save the two CSV files listed in `prepare.py` there by hand.

Data: COVID-19 Data Repository by CSSE at Johns Hopkins University, CC BY 4.0.
Dong E, Du H, Gardner L (2020). Lancet Infect Dis 20(5):533-534. doi:10.1016/S1473-3099(20)30120-1
