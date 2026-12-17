/* GeoTIFF d'altitudes en mètres (bande 1), pas de 20 m entre centres.
   Bandes : 1 = Sx (vers la droite), 2 = Sy (vers le bas), 3 = Sm (norme).
   Un Sx ou un Sy positif indique que l'altitude diminue vers le voisin. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <gdal.h>
#include <cpl_error.h>

static CPLErr ecrire_pentes_xy(GDALRasterBandH relief, GDALRasterBandH bande_x,
                              GDALRasterBandH bande_y, GDALRasterBandH bande_m)
{
    const double pas_x = 20;
    const double pas_y = 20;
    const int largeur = GDALGetRasterBandXSize(relief);
    const int hauteur = GDALGetRasterBandYSize(relief);
    GDALRasterBandH masque = GDALGetMaskBand(relief); //vérifie quelles valeures peuvent etre employées (validity mask)
    if (largeur < 1 || hauteur < 1 || masque == NULL) return CE_Failure;

    int a_nodata = 0;
    double nodata = GDALGetRasterNoDataValue(relief, &a_nodata); // Trouve quel valeur de nodata est utilisé dans le .tif source (car NoData peux etre assigné de différentes manières)
    if (a_nodata && GDALGetRasterDataType(relief) == GDT_Float32) { //Convertir les types de données afin de rendre la comparaison avec NoData plus fiable
        nodata = (double)(float)nodata;
    }

    /* Les lectures GDAL renvoient les valeurs brutes (les valeures stockées dans le Tif, qui ont besoin d'etre converties
    en valeures réelles). . L'échelle multiplie
       le dénivelé et le décalage vertical constant s'annule. */
    int a_echelle = 0;
    double echelle = GDALGetRasterScale(relief, &a_echelle); //récupère l'échelle du Tif entrant
    if (!a_echelle) echelle = 1.0;

    double *altitude = calloc((size_t)largeur, sizeof(*altitude)); //crée un tableau pour les altitudes
    double *precedente = calloc((size_t)largeur, sizeof(*precedente)); // crée un deuxieme tableau pour les altitudes (utile pour le calcul)
    unsigned char *valide = calloc((size_t)largeur, sizeof(*valide));
    float *pente_x = calloc((size_t)largeur, sizeof(*pente_x)); //Creation du tableau pour Sx
    float *pente_y = calloc((size_t)largeur, sizeof(*pente_y)); //Creation du tableau pour Sy
    float *pente_m = calloc((size_t)largeur, sizeof(*pente_m)); //Création du tableau pour Sm
    CPLErr statut = CE_Failure;
    if (altitude == NULL || precedente == NULL || valide == NULL || //vérification de l'allocaiton de mémoire
        pente_x == NULL || pente_y == NULL || pente_m == NULL) {
        fprintf(stderr, "Mémoire insuffisante pour traiter le raster.\n");
        goto fin;
    }

    for (int y = 0; y < hauteur; y++) {
        if (GDALRasterIO(relief, GF_Read, 0, y, largeur, 1,
                         altitude, largeur, 1, GDT_Float64, 0, 0) != CE_None ||
            GDALRasterIO(masque, GF_Read, 0, y, largeur, 1,
                         valide, largeur, 1, GDT_Byte, 0, 0) != CE_None) {
            goto fin;
        }

        /* Un NaN se propage dans toute différence qui utilise cette altitude. */
        for (int x = 0; x < largeur; x++) {
            if (!valide[x] || !isfinite(altitude[x]) ||
                (a_nodata && altitude[x] == nodata)) {
                altitude[x] = NAN;
            }
        }

        /* Le voisin du bas de (x,y-1) est maintenant disponible.
           pente_x contient encore les Sx de cette même ligne y-1. */
        if (y > 0) {
            for (int x = 0; x < largeur; x++) {
                double denivele = (precedente[x] - altitude[x]) * echelle;
                pente_y[x] = (float)(denivele / pas_y);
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

        /* Sx du pixel (x,y) : son voisin de droite est dans la même ligne. */
        for (int x = 0; x < largeur - 1; x++) {
            double denivele = (altitude[x] - altitude[x + 1]) * echelle;
            pente_x[x] = (float)(denivele / pas_x);
        }
        pente_x[largeur - 1] = NAN;
        if (GDALRasterIO(bande_x, GF_Write, 0, y, largeur, 1,
                         pente_x, largeur, 1, GDT_Float32, 0, 0) != CE_None) {
            goto fin;
        }

        /* Garde la ligne courante pour le prochain tour, sans la recopier. */
        double *temporaire = precedente;
        precedente = altitude;
        altitude = temporaire;
    }

    /* La dernière ligne n'a pas de voisine en dessous pour calculer Sy et Sm. */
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
    free(pente_m);
    free(pente_y);
    free(pente_x);
    free(valide);
    free(precedente);
    free(altitude);
    return statut;
}

/* Conserve le positionnement des pixels et le système de coordonnées du relief. */
static CPLErr copier_grille(GDALDatasetH entree, GDALDatasetH sortie)
{
    const char *type_pixel = GDALGetMetadataItem(entree, "AREA_OR_POINT", NULL);
    if (type_pixel != NULL &&
        GDALSetMetadataItem(sortie, "AREA_OR_POINT", type_pixel, NULL) != CE_None) {
        return CE_Failure;
    }

    const char *projection = GDALGetProjectionRef(entree);
    if (projection != NULL && projection[0] != '\0' &&
        GDALSetProjection(sortie, projection) != CE_None) {
        return CE_Failure;
    }

    double transformation[6];
    if (GDALGetGeoTransform(entree, transformation) == CE_None) {
        return GDALSetGeoTransform(sortie, transformation);
    }

    int nb_points = GDALGetGCPCount(entree);
    if (nb_points > 0) {
        return GDALSetGCPs(sortie, nb_points, GDALGetGCPs(entree),
                           GDALGetGCPProjection(entree));
    }
    return CE_None;
}

/* Chaque bande a son propre tableau de valeurs et déclare NaN comme NoData. */
static CPLErr configurer_bande(GDALRasterBandH bande, const char *nom)
{
    if (bande == NULL) return CE_Failure;
    GDALSetDescription(bande, nom);
    if (GDALSetRasterNoDataValue(bande, NAN) != CE_None) return CE_Failure;
    return GDALSetRasterUnitType(bande, "m/m");
}

/* Écrit le GeoTIFF au chemin indiqué. Renvoie 0 en cas de succès. */
int creer_pentes_xy(const char *chemin_entree = = "../data/height20.tif";, const char *chemin_sortie= = "../data/pentes_3bandes.tif";)
{
    GDALAllRegister();
    GDALDatasetH entree = GDALOpen(chemin_entree, GA_ReadOnly);
    if (entree == NULL) return EXIT_FAILURE;

    GDALDatasetH sortie = NULL;
    GDALDriverH gtiff = GDALGetDriverByName("GTiff");
    GDALRasterBandH relief = GDALGetRasterBand(entree, 1);
    int fichier_reserve = 0;
    int resultat = EXIT_FAILURE;
    if (gtiff == NULL || relief == NULL) goto fin;

    /* Le mode exclusif de C11 protège un fichier de sortie déjà existant. */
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

fin:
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
    if (fichier_reserve && resultat != EXIT_SUCCESS) remove(chemin_sortie);
    return resultat;
}

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "Utilisation : %s elevations.tif pentes_3bandes.tif\n", argv[0]);
        return EXIT_FAILURE;
    }
    int resultat = creer_pentes_xy(argv[1], argv[2]);
    if (resultat == EXIT_SUCCESS) printf("Pentes écrites dans %s\n", argv[2]);
    return resultat;
}

// coded with Claude Sonnet 5.5, and ChatGPT 6.2 Astra
