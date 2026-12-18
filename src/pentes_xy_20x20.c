/*
 * Lac des Dix catchment model | Terrain slopes on a 20 m grid
 *
 * Before each simulation, MATLAB calls this program to convert band 1 of
 * the digital elevation model (DEM) into three terrain layers. MATLAB
 * uses them to route runoff and estimate infiltration during rainfall.
 *
 * Running from the project's src directory on Linux
 *   gcc 'pentes_xy_20x20(2).c' -o pentes_xy $(gdal-config --cflags) -lgdal -lm
 *   ./pentes_xy ../data/height20.tif ../data/pentes_3bandes.tif
 *
 * Section 2 of catchment_runoff_model.mlx compiles pentes_xy_20x20.c.
 * To use this copy with that script, save it under the name the script
 * expects or update the compiler command to quote the name with "(2)".
 * The script deletes the old output first. When running by hand, choose
 * a new output path if the previous GeoTIFF still exists.
 *
 * Reading the three output bands
 *   Let z(y,x) be elevation in metres. On this north-up grid, x increases
 *   to the right (east) and y increases down the raster (south). Each
 *   difference is the drop from the current cell to the indicated cell.
 *
 *   Band   MATLAB array   Value at the current cell [m/m]
 *     1    slope_x        Sx = (z(y,x) - z(y,x+1)) / 20
 *     2    slope_y        Sy = (z(y,x) - z(y+1,x)) / 20
 *     3    slope_abs      Sm = sqrt(Sx*Sx + Sy*Sy)
 *
 *   For example, a cell at 100 m with 97 m to its east and 104 m to its
 *   south gives Sx = +0.15, Sy = -0.20 and Sm = 0.25. MATLAB selects
 *   the east and north neighbours as potential receivers in this case.
 *   C samples only the east and south neighbours. A negative Sy means
 *   the south cell is higher. MATLAB infers a northward slope without
 *   comparing the centre and north elevations.
 *
 * How MATLAB uses the result
 *   Section 3 excludes a cell if any slope band, the vegetation index
 *   (NDVI) or the elevation is NaN. This excludes the last row and last
 *   column. A slope of zero is valid and represents flat ground.
 *   Section 5 finds valid neighbours. Section 6 selects the receivers.
 *     target_x uses the east neighbour for Sx > 0 and west for Sx < 0.
 *     target_y uses the south neighbour for Sy > 0 and north for Sy < 0.
 *   A zero component gives no flow on that axis. In calculate_flows,
 *   outflow with no valid receiver leaves the modelled catchment.
 *
 *   Section 6 uses band 3 for vegetation absorption. For flow it recomputes
 *   Sm = hypot(Sx,Sy) in double precision. When Sm > 0, the x factor is
 *   sqrt(Sm) * |Sx| / Sm = |Sx| / sqrt(Sm), and likewise for y. Both
 *   factors stay zero on flat ground. MATLAB applies water depth and the
 *   Strickler coefficient later, so the bands are independent of rainfall.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <gdal.h>
#include <cpl_error.h>

/*
 * Stream the DEM from top to bottom. Sx needs only one row, but Sy needs
 * the row below it. After reading row y, finish Sy and Sm for row y-1
 * before reusing pente_x for row y. The caller owns all four GDAL bands.
 */
static CPLErr ecrire_pentes_xy(GDALRasterBandH relief, GDALRasterBandH bande_x,
                              GDALRasterBandH bande_y, GDALRasterBandH bande_m)
{
    /* Keep both spacings consistent with the DEM and MATLAB's
       pixel_side_length. Copying the geotransform does not set these
       constants or check the input resolution. */
    const double pas_x = 20;
    const double pas_y = 20;
    const int largeur = GDALGetRasterBandXSize(relief);   /* number of columns */
    const int hauteur = GDALGetRasterBandYSize(relief);   /* number of rows    */

    /* In the GDAL mask, zero marks an invalid cell. A nonzero sample
       still needs to pass the finite-value and NoData checks below. */
    GDALRasterBandH masque = GDALGetMaskBand(relief);
    if (largeur < 1 || hauteur < 1 || masque == NULL) return CE_Failure;

    /* GDAL sets a_nodata when the band declares a missing-value marker.
       If the flag is false, a height of zero can be a real elevation. */
    int a_nodata = 0;
    double nodata = GDALGetRasterNoDataValue(relief, &a_nodata);
    /* Match the precision of a Float32 sample before comparing it with
       the marker. Reading the sample as a double preserves its rounding. */
    if (a_nodata && GDALGetRasterDataType(relief) == GDT_Float32) {
        nodata = (double)(float)nodata;
    }

    /* Physical elevation = raw sample * scale + offset. Both cells use
       the same offset, so it cancels when we subtract their elevations.
       Compare raw samples with NoData before scaling the difference. */
    int a_echelle = 0;
    double echelle = GDALGetRasterScale(relief, &a_echelle);
    if (!a_echelle) echelle = 1.0;

    /* Each buffer spans one row. The two elevation buffers exchange
       roles after each pass, so memory use grows only with grid width.
       Store the three slope rows as Float32 to match MATLAB's 'single'. */
    double *altitude = calloc((size_t)largeur, sizeof(*altitude));  /* row y */
    double *precedente = calloc((size_t)largeur, sizeof(*precedente));  /* row y-1 */
    unsigned char *valide = calloc((size_t)largeur, sizeof(*valide));  /* mask for row y */
    float *pente_x = calloc((size_t)largeur, sizeof(*pente_x));
    float *pente_y = calloc((size_t)largeur, sizeof(*pente_y));
    float *pente_m = calloc((size_t)largeur, sizeof(*pente_m));

    /* From here on, every error leads to fin. Mark success only after
       writing the last row of every band. */
    CPLErr statut = CE_Failure;
    if (altitude == NULL || precedente == NULL || valide == NULL ||
        pente_x == NULL || pente_y == NULL || pente_m == NULL) {
        fprintf(stderr, "Not enough memory to process the raster.\n");
        goto fin;
    }

    for (int y = 0; y < hauteur; y++) {
        /* GDAL uses zero-based (column, row) offsets. Both reads start at
           (0,y) and span largeur columns by one row. The same cell at
           column x appears in MATLAB at (y+1,x+1). */
        if (GDALRasterIO(relief, GF_Read, 0, y, largeur, 1,
                         altitude, largeur, 1, GDT_Float64, 0, 0) != CE_None ||
            GDALRasterIO(masque, GF_Read, 0, y, largeur, 1,
                         valide, largeur, 1, GDT_Byte, 0, 0) != CE_None) {
            goto fin;
        }

        /* Replacing invalid heights with NaN propagates missing data
           through the arithmetic. A missing centre invalidates all three
           bands. A missing east neighbour affects Sx and Sm, while a
           missing south neighbour affects Sy and Sm. */
        for (int x = 0; x < largeur; x++) {
            if (!valide[x] || !isfinite(altitude[x]) ||
                (a_nodata && altitude[x] == nodata)) {
                altitude[x] = NAN;
            }
        }

        /* At y = 0 there is no previous row. On every later pass,
           precedente[x] lies directly above altitude[x]. Their difference
           belongs to the upper cell, so both writes below target y-1.
           At this point pente_x still contains Sx for that same row. */
        if (y > 0) {
            for (int x = 0; x < largeur; x++) {
                double denivele = (precedente[x] - altitude[x]) * echelle;
                pente_y[x] = (float)(denivele / pas_y);
                /* Use the two stored Float32 components so the magnitude
                   agrees with the values passed to MATLAB. */
                double sx = pente_x[x];
                double sy = pente_y[x];
                pente_m[x] = (float)sqrt(sx * sx + sy * sy);
            }
            if (GDALRasterIO(bande_y, GF_Write, 0, y - 1, largeur, 1,
                             pente_y, largeur, 1, GDT_Float32, 0, 0) != CE_None ||
                GDALRasterIO(bande_m, GF_Write, 0, y - 1, largeur, 1,
                             pente_m, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
                goto fin;
            }
        }

        /* We can now use pente_x for the current row.
           Stop at the penultimate column so x+1 stays inside the row. */
        for (int x = 0; x < largeur - 1; x++) {
            double denivele = (altitude[x] - altitude[x + 1]) * echelle;
            pente_x[x] = (float)(denivele / pas_x);
        }
        /* The last column has no east neighbour. Its missing Sx will
           also make Sm undefined, even if Sy is available. */
        pente_x[largeur - 1] = NAN;
        if (GDALRasterIO(bande_x, GF_Write, 0, y, largeur, 1,
                         pente_x, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
            goto fin;
        }

        /* Keep the row just read for the next vertical difference.
           The old previous-row buffer is free for the next GDAL read.
           Swapping pointers avoids copying every elevation in the row. */
        double *temporaire = precedente;
        precedente = altitude;
        altitude = temporaire;
    }

    /* No further read will finish the bottom row. Its Sx was already
       written, but Sy and Sm have no value without a southern neighbour.
       This also handles a DEM with only one row. */
    for (int x = 0; x < largeur; x++) {
        pente_y[x] = NAN;
        pente_m[x] = NAN;
    }
    if (GDALRasterIO(bande_y, GF_Write, 0, hauteur - 1, largeur, 1,
                     pente_y, largeur, 1, GDT_Float32, 0, 0) != CE_None ||
        GDALRasterIO(bande_m, GF_Write, 0, hauteur - 1, largeur, 1,
                     pente_m, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
        goto fin;
    }
    statut = CE_None;

fin:
    /* free(NULL) is safe if an allocation failed. The two elevation
       pointers still refer to distinct buffers after any number of swaps. */
    free(pente_m);
    free(pente_y);
    free(pente_x);
    free(valide);
    free(precedente);
    free(altitude);
    return statut;
}

/*
 * Preserve the spatial reference without resampling. MATLAB combines
 * height, slope and NDVI by array index. The NDVI raster must already
 * have the same dimensions, extent and orientation as the DEM.
 */
static CPLErr copier_grille(GDALDatasetH entree, GDALDatasetH sortie)
{
    /* Preserve whether each sample represents an area or a point. */
    const char *type_pixel = GDALGetMetadataItem(entree, "AREA_OR_POINT", NULL);
    if (type_pixel != NULL &&
        GDALSetMetadataItem(sortie, "AREA_OR_POINT", type_pixel, NULL) != CE_None) {
        return CE_Failure;
    }

    /* Keep the input coordinate reference system, if supplied. */
    const char *projection = GDALGetProjectionRef(entree);
    if (projection != NULL && projection[0] != '\0' &&
        GDALSetProjection(sortie, projection) != CE_None) {
        return CE_Failure;
    }

    /* These six coefficients map pixel coordinates to map coordinates
       using the grid origin, pixel spacing and any rotation. */
    double transformation[6];
    if (GDALGetGeoTransform(entree, transformation) == CE_None) {
        return GDALSetGeoTransform(sortie, transformation);
    }

    /* If the affine transform is missing, copy ground control points
       when available. An unreferenced input remains unreferenced. */
    int nb_points = GDALGetGCPCount(entree);
    if (nb_points > 0) {
        return GDALSetGCPs(sortie, nb_points, GDALGetGCPs(entree),
                           GDALGetGCPProjection(entree));
    }
    return CE_None;
}

/* Label each band for GIS viewers. Declaring NaN as NoData keeps
   missing values distinct from valid zero slopes in all three bands. */
static CPLErr configurer_bande(GDALRasterBandH bande, const char *nom)
{
    if (bande == NULL) return CE_Failure;
    GDALSetDescription(bande, nom);
    if (GDALSetRasterNoDataValue(bande, NAN) != CE_None) return CE_Failure;
    return GDALSetRasterUnitType(bande, "m/m");
}

/* Manage the input and output datasets. The GDAL helpers report
   CE_None on success. This function returns the process exit status
   that main passes back to the shell or MATLAB's system call. */
int creer_pentes_xy(const char *chemin_entree, const char *chemin_sortie)
{
    /* Register drivers before opening the DEM. Only band 1 is used. */
    GDALAllRegister();
    GDALDatasetH entree = GDALOpen(chemin_entree, GA_ReadOnly);
    if (entree == NULL) return EXIT_FAILURE;

    GDALDatasetH sortie = NULL;
    GDALDriverH gtiff = GDALGetDriverByName("GTiff");
    GDALRasterBandH relief = GDALGetRasterBand(entree, 1);
    int fichier_reserve = 0;
    int resultat = EXIT_FAILURE;
    if (gtiff == NULL || relief == NULL) goto fin;

    /* Reserve the output path with an exclusive create. If a file is
       already there, fopen fails and fichier_reserve remains zero.
       Cleanup must never remove a file that predates this run. */
    FILE *reservation = fopen(chemin_sortie, "wbx");
    if (reservation == NULL) {
        perror(chemin_sortie);
        goto fin;
    }
    fichier_reserve = 1;
    if (fclose(reservation) != 0) {
        perror(chemin_sortie);
        goto fin;
    }

    /* GDAL now opens the reserved path as a three-band GeoTIFF on
       the same grid. No elevation samples are copied to the output. */
    sortie = GDALCreate(gtiff, chemin_sortie,
                        GDALGetRasterXSize(entree), GDALGetRasterYSize(entree),
                        3, GDT_Float32, NULL);
    if (sortie == NULL || copier_grille(entree, sortie) != CE_None) goto fin;

    /* GDAL numbers bands from 1. MATLAB reads them by position with
       slopes(:,:,1), slopes(:,:,2) and slopes(:,:,3), so order matters. */
    GDALRasterBandH bande_x = GDALGetRasterBand(sortie, 1);
    GDALRasterBandH bande_y = GDALGetRasterBand(sortie, 2);
    GDALRasterBandH bande_m = GDALGetRasterBand(sortie, 3);
    if (configurer_bande(bande_x, "Sx") != CE_None ||
        configurer_bande(bande_y, "Sy") != CE_None ||
        configurer_bande(bande_m, "Sm") != CE_None) goto fin;

    if (ecrire_pentes_xy(relief, bande_x, bande_y, bande_m) == CE_None) {
        resultat = EXIT_SUCCESS;
    }

fin:
    /* GDAL may flush cached data on close. A late write error makes
       the whole run fail. GDAL 3.7 and later return a status directly.
       Older versions require checking the error state after closing. */
    if (sortie != NULL) {
#if GDAL_VERSION_NUM >= 3070000
        if (GDALClose(sortie) != CE_None) resultat = EXIT_FAILURE;
#else
        CPLErrorReset();
        GDALClose(sortie);
        if (CPLGetLastErrorType() >= CE_Failure) resultat = EXIT_FAILURE;
#endif
    }
    GDALClose(entree);
    /* Discard an incomplete output only if this run reserved its path. */
    if (fichier_reserve && resultat != EXIT_SUCCESS) remove(chemin_sortie);
    return resultat;
}

/* argc counts the executable name as well as the two file paths. */
int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "Usage: %s elevation.tif slopes_3bands.tif\n", argv[0]);
        return EXIT_FAILURE;
    }
    int resultat = creer_pentes_xy(argv[1], argv[2]);
    if (resultat == EXIT_SUCCESS) printf("Slopes written to %s\n", argv[2]);
    return resultat;
}

/*
 * Development history and use of AI
 *
 * 1. The author wrote the first draft of the C program by hand.
 * 2. The author debugged the draft and identified issues to resolve.
 * 3. Claude Sonnet 5.5 and ChatGPT 6.2 Astra assisted the author in
 *    working through those issues and refining the implementation.
 * 4. The author used AI assistance to review the code and make the
 *    final corrections.
 * 5. OpenAI Codex (based on GPT-6) expanded the author's handwritten
 *    notes on how the code works into the final English comments and
 *    checked the explanations against catchment_runoff_model.mlx.
 *    This documentation pass changed only comments and whitespace.
 */
