# Model grid versions

Three sets of radiative-transfer (radmc-3d) images of Bonnor-Ebert models exist on the laptop, in `/Users/amenshch/Astronomy/+SIMULATIONS_IMAGES/`.
Results computed from different sets must not be mixed.

| Folder | Grid | Opacity | Used for |
|---|---|---|---|
| `260721_RT_BES_radmc3d` | final2 (about 520 nodes) | old normalization (wrong) | all injections of chats 12-14 (`data/injections/2608*`), method paper Table 1 |
| `260814_RT_BES_radmc3d` | final3 (2443 models, 2086 detectable) | old normalization (wrong) | August catalog and recovery tables (17 Aug), hence all chat-14 results and the version-7 checks of 27 Nov (`tests/results_v7/`, `data/results/clouds_v7/`) |
| `260908_RT_BES_radmc3d` | final3, same nodes | corrected, kappa_0 = 10 cm^2 g^-1 | current catalog and recovery tables (from 28 Nov), the hires-correction paper |
| `260910_RT_BES_radmc3d_subdivision` | final3 subdivision | corrected | current subdivision catalog and recovery tables (from 28 Nov) |

## Effect of the opacity correction (28 Nov 2026)

Comparison of the 2086 nodes common to the August and September catalogs: M_BE, SD_emb, T_BE, and all surface-density observables are identical; the SED masses increase (median ratio new/old of M_SED3bs 1.076, 10th-90th percentiles 1.069-1.088) and the SED temperatures decrease (T_SED3bs 0.985).
The underestimation that the corrector removes is therefore about 7% smaller.

| Quantity | August grid | September grid |
|---|---|---|
| Node leave-one-out, uncorrected median M/M_BE | 0.807 | 0.868 |
| Node leave-one-out, four observables: median, scatter, median error | 1.010, 1.13, 0.027 dex | 1.009, 1.13, 0.028 dex |
| Subdivision grid (one sample per node), four observables | 1.007, 1.115, 0.026 dex | 1.008, 1.111, 0.026 dex |
| Seven clouds, median C_M (four observables) | 1.21-1.30 | 1.11-1.21 |
| Seven clouds, median C_M_3D (three observables) | 1.36-1.45 | 1.25-1.34 |

Sources: `tests/results_v7/` and `data/results/clouds_v7/` (August), `tests/results_grid260908/` and `data/results/clouds_grid260908/` (September).
Every number in the method paper and the living document that depends on the grid must be regenerated with the September grid.
