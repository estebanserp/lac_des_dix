# Lac des Dix Catchment Runoff Model

## Project Description
This project was developed as a part of the ENG-270 Computational Methods & Tools course at EPFL.
The model investigates how rainfall intensity and duration influence the water runoff reaching the Lac des Dix in Valais, Switzerland.
C is used to calculate the terrain slopes, while MATLAB simulates water flow, soil infiltration and discharge into the lake.
The catchment is represented by a 2D grid (a GeoTIFF) with a resolution of 20m by 20m pixels.


### Input files
The input files can be found in the "data/" directory:
- "height20.tif": digital elevation model containing altitude values for each pixel in our catchment [m].
- "NDVI20.tif": normalized difference vegetation index used for terrain classification (in the range of -1 and 1).

The C program generates 3 GeoTIFF files from the altitude data describing the slope of the terrain:
- "Sx20.tif": slope in the x-direction
- "Sy20.tif": slope in the y-direction
- "Sm20.tif": magnitude of the slope


### Output files
The program automatically creates a results folder in the "results/" directory every time we run a new rainfall scenario. It contains the following files:
- "results.csv": 1 row table containing the selected rainfall parameters (rainfall intensity and duration, total lake input volume, estimated lake level rise and computational time of the program)
- "hydrograph_data.csv": 2 column table containing the water discharge rates into the lake every 60 seconds from t=0 to t=simulation_duration
- "hydrograph.png": graph of water discharge into the lake over time (our "hydrograph_data.csv" file be converted into a plot)
- "soil_absorption.png": distribution map of water i.e. visual of how much water (in terms of depth) catchment pixels absorb after a given time (the maximum water absorption depth corresponding to the soil saturation threshold)

Generated files are excluded from the Git repository using ".gitignore".


### Report
The final report is found by going to "docs/report.pdf".
The report explains the methodology, mathematical and physical theory, simulation results and its conclusions.


## Running the program

### Dependencies
The following software and librariers are required:
- MATLAB (R2025b was used for this project)
- MATLAB Mapping Toolbox (necessary to read GeoTIFF files using "readgeoraster", can be installed through MATLAB Add-On Explorer)
- GCC compiler
- GDAL development library

For Linux (Ubuntu / EPFL SIE VDI):

Install GCC and GDAL using the terminal:
```bash
sudo apt install gcc libgdal-dev
```
For Windows:
Install MSYS2 and run the following command in the MSYS2 UCRT64 terminal:

```bash
pacman -S mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gdal
```

For macOS
Install Homebrew and run the following command in the terminal:

```bash
brew install gcc gdal
```

### Build
Before running the model, compile the C program from the root directory of the repository using:

```bash
mkdir -p bin
gcc src/pentes_xy_20x20.c -o bin/calculate_slopes $(gdal-config --cflags) $(gdal-config --libs) -lm
```

The compiled executable is stored in `bin/` and is used to generate the directional and absolute slope rasters from the altitude GeoTIFF.

The executable is generated locally and is not included in the repository.


### Execute
Once the dependencies are installed and the C program has been compiled:

1. Open "src/catchment_runoff_model.mlx" in MATLAB.
2. In Section 1: Input parameters, specify 2 things:
- the desired rainfall intensity in mm per hour ("rainfall_intensity")
- the duration of rainfall in hours ("rainfall_duration")
3. Save the modified script
4. From the root directory of the repository, run the following command in the terminal:

```bash
matlab -batch "addpath('src'); catchment_runoff_model"
```

The program automatically generates the slope rasters, classifies the terrain, simulates rainfall–runoff processes and calculates the resulting discharge into the lake.

All numerical results and figures are automatically saved in a scenario-specific subfolder within the "results/" directory.

To simulate a different rainfall scenario, modify the rainfall parameters and execute the program again.

One important thing to note:
Due to the computational complexity of the model, each simulation might take 20 minutes or more, depending on the rainfall scenario and available computing resources.


## Acknowledgments

## Contributors
Authors: Johann Dicken, Johan Renko and Esteban Serp


### Data sources
- [swissALTI3D – swisstopo](https://www.swisstopo.admin.ch/de/hoehenmodell-swissalti3d): Digital elevation model used for altitude data and terrain slope calculations.
- [SWISSIMAGE RS – swisstopo](https://www.swisstopo.admin.ch/de/orthobilder-swissimage-rs): Multispectral imagery used to calculate NDVI and classify terrain.
- [MeteoSwiss](https://www.meteoswiss.admin.ch/): Reference for the selection of rainfall scenarios.

The geographical data we used was initially processed in QGIS and resampled to a less computationally intensive spatial resolution of 20m x 20m pixels.

### Code
Claude Sonnet 5.5 was used in "catchment_runoff_model.mlx" to visualize the saturation map in Section 10: Create soil saturation map and to build the ode numerical solver in Section 11: Define model functions: catchment_ODE and calculate_flows

ChatGPT 6.2 was used to generate parts of "README.md" (subsections "Dependencies", "Build" and "Execute") and ".gitignore".

More generally, ChatGPT 6.2 and Claude Sonnet 5.5 were used to assist with MATLAB code development, understanding programming concepts, structuring the model, debugging and automating result exports.
