# MyelomaRisk

This repository contains the analysis workflow accompanying our manuscript, *Routine Blood Biomarkers Reveal a Preclinical Continuum of Multiple Myeloma Risk*.

In this study, we investigated whether routinely measured blood biomarkers are associated with future multiple myeloma (MM) risk in the general population. Using prospective UK Biobank data, we characterized biomarker associations with incident MM, evaluated nonlinear dose–response patterns, examined pre-diagnostic biomarker trajectories, and developed biomarker-informed risk prediction models.

A companion risk-prediction site is under development at `https://myelomarisk.org` for collaborative preview of the prediction framework described in the manuscript.

## Code organization

- `Part1_Overview_and_Baseline_Characteristics`  
  Defines the analytic cohort, prepares baseline descriptive tables, and generates overview figures for the study population and biomarker distributions.

- `Part2_Biomarker_Association_and_Cox`  
  Performs biomarker-wide association analyses and Cox proportional hazards models to identify blood biomarkers associated with incident multiple myeloma.

- `Part3_RCS_Analysis`  
  Fits restricted cubic spline models to assess potential nonlinear associations between biomarkers and multiple myeloma risk.

- `Part4_Trajectory_Analysis`  
  Examines pre-diagnostic biomarker trajectories across time-to-diagnosis windows to characterize the temporal evolution of biomarker deviations before MM diagnosis.

- `Part5_Sensitivity_Analysis`  
  Conducts sensitivity analyses, including alternative sample restrictions and competing-risk settings, to evaluate the robustness of the main findings.

- `Part6_Prediction`  
  Develops and internally validates prediction models integrating clinical variables and blood biomarkers, and generates outputs used in the companion prediction site.

## Citation

If you use this code or find the workflow helpful, please cite the accompanying manuscript:

```bibtex
@misc{myelomarisk2026,
  title={Routine Blood Biomarkers Reveal a Preclinical Continuum of Multiple Myeloma Risk},
  author={Bingjie Li, Jiadai Xu, Yiqing Sun, Feiyue Pan, Shing-Tung Yau, Peng Liu and Zhigang Yao},
  year={2026},
  journal={Technical report}
}
```

## Data availability

This project uses UK Biobank data obtained under approved access procedures. The data analyzed in this study were accessed under UK Biobank application 146760.

Because UK Biobank data are not publicly redistributable, this repository does not include the raw study data. Researchers who wish to reproduce the analyses must obtain their own approval from UK Biobank and access the data directly under the relevant terms and conditions.

## Notes

This repository is intended to mirror the main analytic workflow used in the manuscript. File names, intermediate objects, and plotting scripts may be updated as the manuscript evolves.

## Contact

Contact Email: zhigang.yao@nus.edu.sg

Copyright (c) 2026 Yao group
