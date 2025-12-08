# Environmental-conditions-and-disease
Data and code for analysis conducted in modelling portion of environmental conditions and disease paper which identifies variables associated with SCTLD.

Four R markdown files are included: 

SCTLD prevalence uses DRM, CREMP and SECREMP data to assess disease susceptibility. SCTLD severity which uses CREMP and SECREMP data to assess mortality associated with disease.
Both sets of analyses use environmental data from NOAA Ocean Color and temperature data from CREMP and SECREMP. The initial datasets were processed and manipulated using the files Disease prev environmental and benthic join and Disease severity environmental join from the compiled datasets Kd 490nm.csv, Daily temperature.csv, Chlorophyll_a conc.csv, PAR conc.csv, SCTLD severity.csv, SCTLD prevalence.csv.

Parameter variable notes

Environmental data - from MODIS (Moderate Resolution Imaging Spectroradiometer) aqua (crosses equator at 1.30pm ever 2 days) satellite (https://oceancolor.gsfc.nasa.gov/l3/)
Downloaded monthly averages at 4km resolution - citation - NASA Goddard Space Flight Center, Ocean Ecology Laboratory, Ocean Biology Processing Group.
Moderate-resolution Imaging Spectroradiometer (MODIS) Aqua {Dataset Name} Data; NASA OB.DAAC, Greenbelt, MD, USA. doi: {DOI}.Accessed on 11/18/2024

Data extracted from 27.2N - 24N; -83W -79W, monthly mapped @ 4km resolution

Chl = monthly Chlorophyll a concentration mg m-3 (nutrient proxy)

KD = monthly diffuse attentuation coefficient at 490nm m-1 (turbidity proxy)

PAR = monthly surface downwelling photosynthetic flux in air measured in einstein m-2 day-1 (how much sunlight)

No data 2021-06 or 2018-07 or 2018-05 or or 2019-05 or 2019-10 or 2015-09

Salinity - from HYCOM, daily at 4 km resolution - converted to monthly mean

2013-2019 daily salinity with correct time
2019-2022 hourly data, too large to extract combined, dates are hard to convert therefore are collated with year and mean month for analysis - months Jan-Jun are month = 06, months Jul-Dec are month = 12
2020-2021 Florida Keys and Tortugas
2021-2022 Dry Tortugas only

All data at 4km (1/25th) resolution

Benthic Data

SCTLD prevalence: Abundance = MCAV abundance per site
			SCTLD = number of colonies with SCTLD
			Prevalence = SCTLD/Abundance

SCTLD severity: Rel.change.1 = change from t to t+1
		    Rel.change.2 = change from t to t+2
		    Abs.change = number of colony change t to t+1		
		    
		    Na = no calculation as no colonies
		    Inf = from zero colonies in t to 0> in year t+n	

# Many collinear variables removed- chl and kd correlated at all stages and therefore only chl.max selected, par.max and par.mean highly correlated therefore par mean removed,Temp.min adn temp mean (and min.3, mean.3) collinear and therefore removed, heat.3 and heat.yr collinear
