# Dual-Waveguide Pinching Antennas for PLS: Parallel Placement or Orthogonal Placement?

**Yang Lu, Xinke Xie, Yanqing Xu, Bo Ai, Octavia A. Dobre, and Arumugam Nallanathan**

*IEEE Transactions on Communications*, vol. 75, pp. 34–46, 2027 · [Paper](https://doi.org/10.1109/TCOMM.2026.3757356) · [arXiv](https://arxiv.org/abs/2510.11044v3)

## Overview

This repository provides MATLAB code for comparing parallel and orthogonal waveguide layouts in a multiuser system with one eavesdropper. The two objectives are [secure sum rate (SSR)](SSR/) and [secure energy efficiency (SEE)](SEE/).

The first stage uses feasibility-enhanced particle swarm optimization (FeaPSO) to place the pinching antennas. The second stage uses successive convex approximation (SCA) to optimize the beamforming and artificial noise vectors. Exhaustive search with a 0.4 m grid (ES-0.4) serves as the placement benchmark.

## Requirements

- **Plotting** requires only MATLAB. The two plotting commands were tested in R2021a.
- **Optimization** requires [CVX](https://cvxr.com/cvx/) with SDPT3 for initialization and a licensed [MOSEK](https://www.mosek.com/) installation for SCA.
- **Optional** Parallel Computing Toolbox lets MATLAB process independent location samples in parallel during the placement search.

## Reproducing the results

### Plot Figures 3 and 4

Run either command from the repository root. Each reads the supplied MAT files without running the optimization.

| Figure | Empirical cumulative distribution | MATLAB command | Reference |
| --- | --- | --- | --- |
| Fig. 3 | Secure sum rate (bit/s/Hz) | `run('SSR/Plot.m')` | [PDF](SSR/CDF_SSR.pdf) |
| Fig. 4 | Secure energy efficiency (bit/J/Hz) | `run('SEE/Plot.m')` | [PDF](SEE/CDF_SEE.pdf) |

Each figure contains four curves covering both layouts and both placement methods. The MATLAB Command Window reports the sample count, mean, and sample standard deviation for each curve. Each supplied case contains 1,000 location realizations.

### Run a new simulation

Start in the repository root. This example finds antenna positions for parallel waveguides, optimizes SSR, and reuses the same positions to optimize SEE.

```matlab
layout = 'parallel';
method = 'PSO';

cd SSR
ssrFile = main(layout, method);
cd ../SEE
seeFile = main(layout, method, ssrFile);
cd ..
```

- Set `layout` to `'orthogonal'` to change the waveguide geometry.
- Set `method` to `'ES-0.4'` to use exhaustive search with two antennas per waveguide.
- To skip the placement search, run `main(layout, method)` from `SEE/`. This loads the corresponding positions from [SEE/data/in_p/](SEE/data/in_p/).

Keep the `cfg` settings in [SSR/main.m](SSR/main.m) and [SEE/main.m](SEE/main.m) identical when sharing positions. Each function saves a new MAT file under its own `data/out/` directory and returns the file path. The plotting commands above always read the supplied results.

To inspect the new results, load the returned files and check the solver status for each realization.

```matlab
ssr = load(ssrFile, 'SSR2_set', 'status');
see = load(seeFile, 'SEE2_set', 'status');
nnz(ssr.status == "Converged")
nnz(see.status == "Converged")
```

## Citation

If you use this code in your research, please cite the paper.

```bibtex
@article{Lu2027DualWaveguide,
  author  = {Lu, Yang and Xie, Xinke and Xu, Yanqing and Ai, Bo and Dobre, Octavia A. and Nallanathan, Arumugam},
  title   = {Dual-Waveguide Pinching Antennas for {PLS}: Parallel Placement or Orthogonal Placement?},
  journal = {IEEE Transactions on Communications},
  year    = {2027},
  volume  = {75},
  pages   = {34--46},
  doi     = {10.1109/TCOMM.2026.3757356}
}
```
