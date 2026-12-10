SplineHarmConstructor - MLD

List of commands to run after loading in a ctd file: 

	python ctd_csv_to_adsn.py bats_ctd_oct1988_dec2025.csv
	
	python filter_ads.py bats_ctd_oct1988_dec2025.ads2 ctd_1988_2025_filtered.ads2
    
    /home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/calc/find_mld/src/./find_mld.x < find_mld_input.txt

    python mld_to_ads.py 1988-2025-MLD.txt 1988-2025-MLD.ads2

    /home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/ncar/timeseries/src/./timeseries_data.x < timeseries_mld_input.txt

