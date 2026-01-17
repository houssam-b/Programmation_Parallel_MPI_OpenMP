#include "ArnMPI.hpp"
#include <climits>
#include <iostream>

using namespace std;

/**
 * @brief Calcule la distance de Hamming entre deux séquences
 *
 * La distance de Hamming compte le nombre de positions où les caractères diffèrent.
 * Exemple : ACGT vs ACAT = 2 (positions 2 et 3 diffèrent)
 *
 * @param seq1 Première séquence ARN
 * @param seq2 Deuxième séquence ARN
 * @return Distance de Hamming (nombre de positions différentes)
 */
int hammingDistance(const string& seq1, const string& seq2) {
    int distance = 0;
    int longueur = seq1.length();

    for (int i = 0; i < longueur; i++) {
        if (seq1[i] != seq2[i]) {
            distance++;
        }
    }

    return distance;
}


/**
 * @brief Broadcast d'un vecteur de strings via MPI
 *
 * Cette fonction envoie toutes les séquences du processus 0 vers tous les autres processus.
 * C'est nécessaire car tous les processus doivent avoir accès à toutes les séquences
 * pour calculer leur partie de la matrice de Hamming.
 *
 * @param sequences Vecteur à broadcaster (rempli sur rank 0, reçu sur les autres)
 * @param n Nombre de séquences
 * @param rank Rang du processus MPI
 */
void broadcast_sequences(vector<string>& sequences, int n, int rank) {

    // Redimensionner le vecteur sur les processus non-0
    if (rank != 0) {
        sequences.resize(n);
    }

    // Broadcaster chaque séquence individuellement
    for (int i = 0; i < n; i++) {
        // D'abord broadcaster la taille de la séquence
        int taille = sequences[i].size();
        MPI_Bcast(&taille, 1, MPI_INT, 0, MPI_COMM_WORLD);

        // Redimensionner la séquence sur les processus non-0
        if (rank != 0) {
            sequences[i].resize(taille);
        }

        // Broadcaster le contenu de la séquence (tableau de caractères)
        // On utilise &sequences[i][0] pour obtenir un pointeur vers le premier caractère
        MPI_Bcast(&sequences[i][0], taille, MPI_CHAR, 0, MPI_COMM_WORLD);
    }
}


/**
 * @brief Calculer la matrice d'adjacence en parallèle avec distances de Hamming
 *
 * Distribution du travail par lignes :
 * - Chaque processus calcule une partie des lignes de la matrice
 * - Distribution équilibrée avec gestion du reste
 * - Application du seuil epsilon : distance < epsilon → arête, sinon ∞
 *
 * Exemple avec 500 séquences et 4 processus :
 * - Processus 0 : lignes 0 à 124   (125 lignes × 500 colonnes)
 * - Processus 1 : lignes 125 à 249 (125 lignes × 500 colonnes)
 * - Processus 2 : lignes 250 à 374 (125 lignes × 500 colonnes)
 * - Processus 3 : lignes 375 à 499 (125 lignes × 500 colonnes)
 *
 * @param sequences Toutes les séquences ARN (disponibles sur tous les processus)
 * @param epsilon Seuil de distance (arête créée si distance < epsilon)
 * @param rank Rang du processus MPI
 * @param nprocs Nombre total de processus
 * @return Matrice d'adjacence n×n (allouée uniquement sur processus 0, nullptr sur les autres)
 */
int* calculer_matrice_hamming_parallele(
    const vector<string>& sequences,
    int epsilon,
    int rank,
    int nprocs
) {
    int n = sequences.size();

    // ===== DISTRIBUTION DU TRAVAIL =====
    // Répartition équilibrée des lignes entre les processus
    int lignes_par_proc = n / nprocs;
    int reste = n % nprocs;

    int debut, fin;
    if (rank < reste) {
        // Les premiers 'reste' processus prennent une ligne supplémentaire
        debut = rank * (lignes_par_proc + 1);
        fin = debut + (lignes_par_proc + 1);
    } else {
        // Les autres processus
        debut = rank * lignes_par_proc + reste;
        fin = debut + lignes_par_proc;
    }

    int nb_lignes_locales = fin - debut;

    if (rank == 0) {
        cout << "Distribution du calcul de Hamming :" << endl;
        cout << "  Lignes par processus : " << lignes_par_proc;
        if (reste > 0) {
            cout << " (+" << reste << " pour les premiers processus)";
        }
        cout << endl << endl;
    }

    // ===== ALLOCATION MÉMOIRE LOCALE =====
    // Chaque processus alloue uniquement pour SES lignes
    int* matrice_locale = new int[nb_lignes_locales * n];

    // ===== CALCUL PARALLÈLE DES DISTANCES DE HAMMING =====
    for (int i = 0; i < nb_lignes_locales; i++) {
        int indice_global = debut + i;

        for (int j = 0; j < n; j++) {
            if (indice_global == j) {
                // Distance à soi-même = 0
                matrice_locale[i * n + j] = 0;
            } else {
                // Calculer la distance de Hamming
                int dist = hammingDistance(sequences[indice_global], sequences[j]);

                // Appliquer le seuil epsilon
                if (dist < epsilon) {
                    matrice_locale[i * n + j] = dist;
                } else {
                    // Pas d'arête (distance infinie)
                    matrice_locale[i * n + j] = INT_MAX;
                }
            }
        }
    }

    // ===== RASSEMBLEMENT DES RÉSULTATS SUR PROCESSUS 0 =====

    int* matrice_globale = nullptr;

    if (rank == 0) {
        // Allouer la matrice complète sur le processus 0
        matrice_globale = new int[n * n];

        // Copier mes propres lignes
        for (int i = 0; i < nb_lignes_locales * n; i++) {
            matrice_globale[i] = matrice_locale[i];
        }

        // Recevoir les lignes des autres processus
        for (int source = 1; source < nprocs; source++) {
            // Calculer combien de lignes ce processus a calculé
            int debut_source, fin_source;
            if (source < reste) {
                debut_source = source * (lignes_par_proc + 1);
                fin_source = debut_source + (lignes_par_proc + 1);
            } else {
                debut_source = source * lignes_par_proc + reste;
                fin_source = debut_source + lignes_par_proc;
            }
            int nb_lignes_source = fin_source - debut_source;

            // Recevoir les données
            MPI_Recv(
                matrice_globale + (debut_source * n),  // Position de destination
                nb_lignes_source * n,                   // Nombre d'éléments
                MPI_INT,
                source,                                 // Source
                0,                                      // Tag
                MPI_COMM_WORLD,
                MPI_STATUS_IGNORE
            );
        }

    } else {
        // Envoyer mes lignes au processus 0
        MPI_Send(
            matrice_locale,           // Données à envoyer
            nb_lignes_locales * n,    // Nombre d'éléments
            MPI_INT,
            0,                        // Destination (processus 0)
            0,                        // Tag
            MPI_COMM_WORLD
        );
    }

    // ===== NETTOYAGE =====
    delete[] matrice_locale;

    // Retourner la matrice globale (nullptr sur tous les processus sauf 0)
    return matrice_globale;
}
