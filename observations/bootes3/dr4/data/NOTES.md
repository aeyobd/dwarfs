The DR4 result is the selection using Gaia DR4's ADQL query of 6 degrees centred on 209.6 22.6 with very basic quality cuts, i.e.:

```
SELECT * FROM gaiadr4.gaia_source WHERE 1 = CONTAINS( POINT(209.6, 26.6), CIRCLE(ra, dec, 6)) AND pmra IS NOT NULL AND pmdec IS NOT NULL
```
