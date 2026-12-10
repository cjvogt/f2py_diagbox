SplineHarmConstructor - Wind

To start, ensure that you have some windspeed data in the .nc file type in these directory on your machine

Then run ./wind_script.x . The routine is described in detail below.

1st: 
	python wind_get.py
Which will write out a .csv and .ads2 filetype for the legacy spline and harmonic routine to work with

Prior to running the timeseries program, call:
	ulimit -s unlimited
To avoid error: Segmentation fault (core dumped)

Then, run:
	/home/prafter/Brix-Diag-Box-Plus-ODB/odb_prg/ncar/timeseries/src/./timeseries_data.x < timeseries_wind.inp
Which will write out all relvant output files with the extension name of the experiment name that is delineated in the input.txt file.

This spline_data output should go into the ws variable in the Interannual Boxmodel in spline.F , and the harm_results should be put in harm_coeff.h for ws as well.

