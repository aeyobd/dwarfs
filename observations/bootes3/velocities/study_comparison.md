| Study     | Method           | $\mu_\text{v}$           | $\sigma_\text{v}$      | $\mu_\text{[Fe/H]}$ | $\sigma_\text{[Fe/H]}$ |
| --------- | ---------------- | ------------------------ | ---------------------- | ------------------- | ---------------------- |
| units     | ---              | $(\text{km s}^{-1})$     | $(\text{km s}^{-1})$   | (dex)               | (dex)                  |
|           |                  |                          |                        |                     |                        |
| Geha+2026 | published        | $190.0\pm1.8$            | $5.23_{-1.7}^{+2.14}$  |                     | $<0.2$ ($2\sigma$)     |
|           | perspective grad | $235.4_{-2.4}^{+2.2}$    | $6.3_{-1.8}^{+2.6}$    | ---                 | ---                    |
|           | velocity grad    | $237.2_{-2.6}^{+2.1}$    | $5.0_{-2.1}^{+2.8}$    | ---                 | ---                    |
|           |                  |                          |                        |                     |                        |
| Li+2026   | published        | $191.22_{-0.80}^{+0.64}$ | $1.69_{-0.85}^{+1.03}$ | $-2.34\pm0.11$      | $0.36_{-0.08}^{+0.10}$ |
|           | perspective grad | $236.0_{-1.3}^{+1.2}$    | $4.7_{-0.9}^{+1.2}$    |                     |                        |
|           | velocity grad    | $237.0_{-0.9}^{+0.8}$    | $2.2_{-0.7}^{+0.9}$    |                     |                        |
|           |                  |                          |                        |                     |                        |
| Combined  | perspective grad | $236.0^{+1.0}_{-1.1}$    | $4.8_{-0.8}^{+1.0}$    |                     |                        |
|           | velocity grad    | $237 \pm 0.7$            | $2.5_{-0.7}^{+0.9}$    |                     |                        |

Notes:

**General** The published values have all been reproduced successfully! We fit three different models for each study:

- published: these are the published values where available, but can be independently reproduced. 
- perspective grad: this model subtracts the apparent velocity gradient arising from the proper motion of a dwarf galaxy (see e.g., walker++)
- velocity grad: This model includes a free-fitting velocity gradient, and likely is most representative. 

**Geha+2026** includes 20 candidate members. However, 4 of these are excluded as the stars are likely or measured velocity variables. Another 5 stars do not exist in *Gaia*, so there are 11 strong members for velocity dispersions. They do not publish a metallicity dispersion, so the values shown here are derived from an MCMC fit.

**Li+2026** find 21 candidate members. They additionally fit a standard mixture model of MW foreground and satellite stars, including nonmember stars, and a likelihood including PMs, metallicities, and los velocities. 

**Combined:** this catalogue is the simple sum of Li+2026 and Geha+2026, including 41 stars for the metallicity fit and 32 stars for the velocity fit. 







The comparison plot: This plot compares the above model results to the literature values for the velocity parameters.