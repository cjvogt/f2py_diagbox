python bats_bottle_to_adsn.py bats_bottle_1988_2025.csv BATS_bottle_1988_2025.ads2
/home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/calc/find_vertgrad/src/./find_vertgrad.x < vertgrad_dcdz.inp
python dcdz2ads.py dcdz dcdz_1988_2025.ads2 --drop-nomld --max-abs 4 --maxdist 0.5
/home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/ncar/timeseries/src/./timeseries_data.x < timeseries_dcdz.inp


