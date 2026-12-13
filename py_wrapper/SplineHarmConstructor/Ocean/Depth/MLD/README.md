SplineHarmConstructor - MLD

These are based on the paths and datafiles from my machine.
Run ./mld_script.x. Below are the commands in that script. Note: This process is currently slow, taking a couple of minutes to process. Note to self to speed up the ctd to adsn routine. 

List of commands to run after loading in a ctd file: 

	python ctd_csv_to_adsn.py bats_ctd_oct1988_dec2025.csv
	
	python filter_ads.py bats_ctd_oct1988_dec2025.ads2 ctd_1988_2025_filtered.ads2
	
	ulimit -s unlimited
    
    /home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/calc/find_mld/src/./find_mld.x < find_mld.inp

    python mld_to_ads.py 1988-2025-MLD.txt 1988-2025-MLD.ads2

    /home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/ncar/timeseries/src/./timeseries_data.x < timeseries_mld.inp

