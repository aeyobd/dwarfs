The DR4 result is the selection using Gaia DR4's ADQL query of 6 degrees centred on 209.6 22.6 with very basic quality cuts, i.e.:

```
SELECT *,
GAIA_PHOT_BP_RP_EXCESS_FACTOR_CORR(phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux, bp_rp, 'DR4') AS c_star
FROM gaiadr4.gaia_source 
WHERE 1 = CONTAINS( POINT(209.6, 26.6), CIRCLE(ra, dec, 6)) 
AND pmra IS NOT NULL 
AND pmdec IS NOT NULL
```

The above query also adds a column `c_star` which contains the corrected flux-excess factor for Gaia DR4 to evaluate photometry. 
