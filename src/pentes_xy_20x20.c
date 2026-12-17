/* Computes terrain slopes from an elevation GeoTIFF and writes them into a
   3-band GeoTIFF that MATLAB reads afterwards.

   Input : elevation raster in metres (band 1), 20 m between pixel centres.
   Output: band 1 = Sx, slope towards the RIGHT neighbour (east)  [m/m]
           band 2 = Sy, slope towards the BOTTOM neighbour (south) [m/m]
           band 3 = Sm, slope magnitude sqrt(Sx^2 + Sy^2)          [m/m]
   A positive Sx or Sy means the terrain goes DOWN towards that neighbour.

   Usage : ./pentes_xy <input_elevation.tif> <output_slopes.tif>          */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <gdal.h>
#include <cpl_error.h>

/* Reads the elevation band row by row and writes Sx, Sy and Sm.
   Only two rows are kept in memory at a time, so large rasters fit in RAM. */
static CPLErr ecrire_pentes_xy(GDALRasterBandH relief, GDALRasterBandH bande_x,
                              GDALRasterBandH bande_y, GDALRasterBandH bande_m)
{
    const double pas_x = 20;   /* pixel size in x [m] */
    const double pas_y = 20;   /* pixel size in y [m] */
    const int largeur = GDALGetRasterBandXSize(relief);   /* number of columns */
    const int hauteur = GDALGetRasterBandYSize(relief);   /* number of rows    */

    /* validity mask: tells for every pixel whether it contains real data */
    GDALRasterBandH masque = GDALGetMaskBand(relief);
    if (largeur < 1 || hauteur < 1 || masque == NULL) return CE_Failure;

    /* NoData value of the input file (if it has one) */
    int a_nodata = 0;
    double nodata = GDALGetRasterNoDataValue(relief, &a_nodata);
    /* round it to float precision, so it compares equal to the stored float values */
    if (a_nodata && GDALGetRasterDataType(relief) == GDT_Float32) {
        nodata = (double)(float)nodata;
    }

    /* Some GeoTIFFs store scaled values (real = raw * scale + offset).
       The offset cancels out in height differences, only the scale matters. */
    int a_echelle = 0;
    double echelle = GDALGetRasterScale(relief, &a_echelle);
    if (!a_echelle) echelle = 1.0;

    /* one row of each quantity */
    double *altitude = calloc((size_t)largeur, sizeof(*altitude));     /* current row      */
    double *precedente = calloc((size_t)largeur, sizeof(*precedente)); /* previous row     */
    unsigned char *valide = calloc((size_t)largeur, sizeof(*valide));  /* mask of the row  */
    float *pente_x = calloc((size_t)largeur, sizeof(*pente_x));        /* Sx of a row      */
    float *pente_y = calloc((size_t)largeur, sizeof(*pente_y));        /* Sy of a row      */
    float *pente_m = calloc((size_t)largeur, sizeof(*pente_m));        /* Sm of a row      */
    CPLErr statut = CE_Failure;
    if (altitude == NULL || precedente == NULL || valide == NULL ||    /* memory check     */
        pente_x == NULL || pente_y == NULL || pente_m == NULL) {
        fprintf(stderr, "Not enough memory to process the raster.\n");
        goto fin;
    }

    for (int y = 0; y < hauteur; y++) {
        /* read elevation and mask of row y */
        if (GDALRasterIO(relief, GF_Read, 0, y, largeur, 1,
                         altitude, largeur, 1, GDT_Float64, 0, 0) != CE_None ||
            GDALRasterIO(masque, GF_Read, 0, y, largeur, 1,
                         valide, largeur, 1, GDT_Byte, 0, 0) != CE_None) {
            goto fin;
        }

        /* invalid pixels become NaN, so every slope that uses them is NaN too */
        for (int x = 0; x < largeur; x++) {
            if (!valide[x] || !isfinite(altitude[x]) ||
                (a_nodata && altitude[x] == nodata)) {
                altitude[x] = NAN;
            }
        }

        /* Now the bottom neighbour of row y-1 is known, so Sy of row y-1 can be
           computed. pente_x still holds Sx of row y-1, so Sm can be computed too. */
        if (y > 0) {
            for (int x = 0; x < largeur; x++) {
                double denivele = (precedente[x] - altitude[x]) * echelle; /* drop to the pixel below [m] */
                pente_y[x] = (float)(denivele / pas_y);
                double sx = pente_x[x];
                double sy = pente_y[x];
                pente_m[x] = (float)sqrt(sx * sx + sy * sy);
            }
            /* write Sy and Sm of row y-1 */
            if (GDALRasterIO(bande_y, GF_Write, 0, y - 1, largeur, 1,
                             pente_y, largeur, 1, GDT_Float32, 0, 0) != CE_None ||
                GDALRasterIO(bande_m, GF_Write, 0, y - 1, largeur, 1,
                             pente_m, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
                goto fin;
            }
        }

        /* Sx of row y: the right neighbour is in the same row */
        for (int x = 0; x < largeur - 1; x++) {
            double denivele = (altitude[x] - altitude[x + 1]) * echelle; /* drop to the right pixel [m] */
            pente_x[x] = (float)(denivele / pas_x);
        }
        pente_x[largeur - 1] = NAN;   /* last column has no right neighbour */
        if (GDALRasterIO(bande_x, GF_Write, 0, y, largeur, 1,
                         pente_x, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
            goto fin;
        }

        /* the current row becomes the previous row (swap pointers instead of copying) */
        double *temporaire = precedente;
        precedente = altitude;
        altitude = temporaire;
    }

    /* last row has no bottom neighbour: Sy and Sm are NaN there */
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

fin:   /* free all memory, also when an error occurred */
    free(pente_m);
    free(pente_y);
    free(pente_x);
    free(valide);
    free(precedente);
    free(altitude);
    return statut;
}

/* Copies position and coordinate system from the elevation file to the output,
   so the slope pixels lie exactly on top of the elevation pixels. */
static CPLErr copier_grille(GDALDatasetH entree, GDALDatasetH sortie)
{
    /* pixel value refers to the whole pixel area or to its centre point */
    const char *type_pixel = GDALGetMetadataItem(entree, "AREA_OR_POINT", NULL);
    if (type_pixel != NULL &&
        GDALSetMetadataItem(sortie, "AREA_OR_POINT", type_pixel, NULL) != CE_None) {
        return CE_Failure;
    }

    /* coordinate reference system (e.g. Swiss LV95) */
    const char *projection = GDALGetProjectionRef(entree);
    if (projection != NULL && projection[0] != '\0' &&
        GDALSetProjection(sortie, projection) != CE_None) {
        return CE_Failure;
    }

    /* geotransform: corner coordinates and pixel size */
    double transformation[6];
    if (GDALGetGeoTransform(entree, transformation) == CE_None) {
        return GDALSetGeoTransform(sortie, transformation);
    }

    /* fallback: some files are georeferenced with control points instead */
    int nb_points = GDALGetGCPCount(entree);
    if (nb_points > 0) {
        return GDALSetGCPs(sortie, nb_points, GDALGetGCPs(entree),
                           GDALGetGCPProjection(entree));
    }
    return CE_None;
}

/* Gives an output band its name, NaN as NoData value and the unit m/m. */
static CPLErr configurer_bande(GDALRasterBandH bande, const char *nom)
{
    if (bande == NULL) return CE_Failure;
    GDALSetDescription(bande, nom);
    if (GDALSetRasterNoDataValue(bande, NAN) != CE_None) return CE_Failure;
    return GDALSetRasterUnitType(bande, "m/m");
}

/* Opens the elevation file, creates the 3-band output file and fills it.
   Returns 0 (EXIT_SUCCESS) if everything worked. */
int creer_pentes_xy(const char *chemin_entree, const char *chemin_sortie)
{
    GDALAllRegister();                                           /* load all GDAL file drivers */
    GDALDatasetH entree = GDALOpen(chemin_entree, GA_ReadOnly);  /* open elevation file        */
    if (entree == NULL) return EXIT_FAILURE;

    GDALDatasetH sortie = NULL;
    GDALDriverH gtiff = GDALGetDriverByName("GTiff");            /* driver for writing GeoTIFF */
    GDALRasterBandH relief = GDALGetRasterBand(entree, 1);       /* elevation = band 1         */
    int fichier_reserve = 0;
    int resultat = EXIT_FAILURE;
    if (gtiff == NULL || relief == NULL) goto fin;

    /* "wbx" creates the file only if it does not exist yet,
       so an existing output is never overwritten by accident */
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

    /* output: same size as the input, 3 bands of 32-bit floats */
    sortie = GDALCreate(gtiff, chemin_sortie,
                        GDALGetRasterXSize(entree), GDALGetRasterYSize(entree),
                        3, GDT_Float32, NULL);
    if (sortie == NULL || copier_grille(entree, sortie) != CE_None) goto fin;

    GDALRasterBandH bande_x = GDALGetRasterBand(sortie, 1);
    GDALRasterBandH bande_y = GDALGetRasterBand(sortie, 2);
    GDALRasterBandH bande_m = GDALGetRasterBand(sortie, 3);
    if (configurer_bande(bande_x, "Sx") != CE_None ||
        configurer_bande(bande_y, "Sy") != CE_None ||
        configurer_bande(bande_m, "Sm") != CE_None) goto fin;

    if (ecrire_pentes_xy(relief, bande_x, bande_y, bande_m) == CE_None) {
        resultat = EXIT_SUCCESS;
    }

fin:   /* close files; closing the output also writes it to disk */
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
    if (fichier_reserve && resultat != EXIT_SUCCESS) remove(chemin_sortie); /* no half-written file */
    return resultat;
}

/* argv[1] = input elevation file, argv[2] = output slope file */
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

// coded with Claude Sonnet 5.5, and ChatGPT 6.2 Astra
