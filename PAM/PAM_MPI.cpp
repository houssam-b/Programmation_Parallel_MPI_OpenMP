#include "PAM_MPI.hpp"
#include <iostream>
#include <cstdlib>
#include <ctime>
#include <climits>
#include <cmath>

using namespace std;


/**
 * @brief Initialise k médoïdes aléatoires distincts
 * @param medoides Tableau des indices des médoïdes (taille k)
 * @param n Nombre total de sommets
 * @param k Nombre de médoïdes
 * @param rank Rang du processus
 */
void initialiser_medoides(int* medoides, int n, int k, int rank) {

    if (rank == 0) {
        unsigned int seed = time(NULL);
        srand(seed);
        cout << "Seed utilisé : " << seed << endl;

        bool* deja_choisi = new bool[n]();

        for (int i = 0; i < k; i++) {
            int sommet;
            do {
                sommet = rand() % n;
            } while (deja_choisi[sommet]);

            medoides[i] = sommet;
            deja_choisi[sommet] = true;
        }

        delete[] deja_choisi;

        cout << "Médoïdes initiaux : ";
        for (int i = 0; i < k; i++) {
            cout << medoides[i] << " ";
        }
        cout << endl;
    }

    MPI_Bcast(medoides, k, MPI_INT, 0, MPI_COMM_WORLD);
}


/**
 * @brief Vérifie si un sommet est un médoïde
 * @param sommet Indice du sommet à vérifier
 * @param medoides Tableau des médoïdes actuels
 * @param k Nombre de médoïdes
 * @return true si le sommet est un médoïde, false sinon
 */
bool est_medoide(int sommet, int* medoides, int k) {
    for (int i = 0; i < k; i++) {
        if (medoides[i] == sommet) {
            return true;
        }
    }
    return false;
}

/**
 * @brief Calcule le coût total en parallèle
 * @param D Matrice des distances (n×n)
 * @param n Nombre de sommets
 * @param medoides Tableau des médoïdes actuels
 * @param k Nombre de médoïdes
 * @param rank Rang du processus
 * @param nprocs Nombre total de processus
 * @return Coût total (somme des distances minimales)
 */
double calculer_cout_parallele(int* D, int n, int* medoides, int k, int rank, int nprocs) {

    int sommets_par_proc = n / nprocs;
    int reste = n % nprocs;

    int debut, fin;
    if (rank < reste) {
        debut = rank * (sommets_par_proc + 1);
        fin = debut + (sommets_par_proc + 1);
    } else {
        debut = rank * sommets_par_proc + reste;
        fin = debut + sommets_par_proc;
    }

    double cout_local = 0.0;

    for (int i = debut; i < fin; i++) {
        int min_dist = INT_MAX;

        for (int m = 0; m < k; m++) {
            int dist = D[i * n + medoides[m]];
            if (dist < min_dist) {
                min_dist = dist;
            }
        }

        cout_local += min_dist;
    }

    double cout_total = 0.0;
    MPI_Allreduce(&cout_local, &cout_total, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    return cout_total;
}



/**
 * @brief Algorithme PAM parallèle par échanges successifs
 * @param D Matrice des distances (n×n)
 * @param n Nombre de sommets
 * @param k Nombre de médoïdes
 * @param medoides Tableau pour stocker les médoïdes finaux (taille k)
 * @param rank Rang du processus
 * @param nprocs Nombre total de processus
 */
void PAM_parallele(int* D, int n, int k, int* medoides, int rank, int nprocs) {

    initialiser_medoides(medoides, n, k, rank);

    if (rank == 0) {
        cout << endl;
    }

    double cout_actuel = calculer_cout_parallele(D, n, medoides, k, rank, nprocs);

    if (rank == 0) {
        cout << "Cout initial : " << cout_actuel << endl << endl;
    }

    bool amelioration = true;
    int iteration = 0;

    while (amelioration) {
        iteration++;
        amelioration = false;

        if (rank == 0) {
            cout << "--- Itération " << iteration << " ---" << endl;
        }

        int sommets_par_proc = n / nprocs;
        int reste = n % nprocs;

        int debut, fin;
        if (rank < reste) {
            debut = rank * (sommets_par_proc + 1);
            fin = debut + (sommets_par_proc + 1);
        } else {
            debut = rank * sommets_par_proc + reste;
            fin = debut + sommets_par_proc;
        }

        // Calcul du coût local actuel
        double cout_local_actuel = 0.0;
        for (int i = debut; i < fin; i++) {
            int min_dist = INT_MAX;
            for (int m = 0; m < k; m++) {
                int dist = D[i * n + medoides[m]];
                if (dist < min_dist) {
                    min_dist = dist;
                }
            }
            cout_local_actuel += min_dist;
        }

        double meilleur_gain_local = 0.0;
        int meilleur_sommet_local = -1;
        int meilleur_idx_medoide_local = -1;

        // Test des échanges locaux
        for (int s = debut; s < fin; s++) {

            if (est_medoide(s, medoides, k)) {
                continue;
            }

            for (int idx_m = 0; idx_m < k; idx_m++) {

                int ancien_medoide = medoides[idx_m];
                medoides[idx_m] = s;

                double cout_local_nouveau = 0.0;
                for (int i = debut; i < fin; i++) {
                    int min_dist = INT_MAX;
                    for (int m = 0; m < k; m++) {
                        int dist = D[i * n + medoides[m]];
                        if (dist < min_dist) {
                            min_dist = dist;
                        }
                    }
                    cout_local_nouveau += min_dist;
                }

                medoides[idx_m] = ancien_medoide;

                double gain_local = cout_local_actuel - cout_local_nouveau;

                if (gain_local > meilleur_gain_local) {
                    meilleur_gain_local = gain_local;
                    meilleur_sommet_local = s;
                    meilleur_idx_medoide_local = idx_m;
                }
            }
        }

        // Coordination MPI pour trouver le meilleur échange global
        double* tous_les_gains = nullptr;
        if (rank == 0) {
            tous_les_gains = new double[nprocs];
        }

        MPI_Gather(&meilleur_gain_local, 1, MPI_DOUBLE,tous_les_gains, 1, MPI_DOUBLE,0, MPI_COMM_WORLD);

        int meilleur_rank = 0;
        double meilleur_gain_global = 0.0;

        if (rank == 0) {
            for (int i = 0; i < nprocs; i++) {
                if (tous_les_gains[i] > meilleur_gain_global) {
                    meilleur_gain_global = tous_les_gains[i];
                }
            }

            if (meilleur_gain_global > 0) {
                int* ranks_meilleurs = new int[nprocs];
                int nb_meilleurs = 0;

                for (int i = 0; i < nprocs; i++) {
                    if (fabs(tous_les_gains[i] - meilleur_gain_global) < 1e-9) {
                        ranks_meilleurs[nb_meilleurs++] = i;
                    }
                }

                // Choix aléatoire parmi les meilleurs
                if (nb_meilleurs > 0) {
                    int choix = rand() % nb_meilleurs;
                    meilleur_rank = ranks_meilleurs[choix];
                }
                // Sinon meilleur_rank reste à 0 (valeur par défaut)

                delete[] ranks_meilleurs;
            }
            // Sinon meilleur_rank reste à 0 (pas de gain, pas d'échange)

            delete[] tous_les_gains;
        }
        
        MPI_Bcast(&meilleur_rank, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(&meilleur_gain_global, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        
        // ===== APPLIQUER L'ÉCHANGE =====

        if (meilleur_gain_global > 0) {

            int echange_info[2];

            if (rank == meilleur_rank) {
                echange_info[0] = meilleur_sommet_local;
                echange_info[1] = meilleur_idx_medoide_local;
            }

            MPI_Bcast(echange_info, 2, MPI_INT, meilleur_rank, MPI_COMM_WORLD);

            int ancien = medoides[echange_info[1]];
            medoides[echange_info[1]] = echange_info[0];

            // Calculer le Cout GLOBAL réel pour vérifier
            double nouveau_cout = calculer_cout_parallele(D, n, medoides, k, rank, nprocs);

            // VÉRIFIER que le coût diminue vraiment globalement
            if (nouveau_cout < cout_actuel) {
                // Accepter l'échange
                amelioration = true;
                cout_actuel = nouveau_cout;

                if (rank == 0) {
                    cout << "Échange : " << echange_info[0] << " ↔ " << ancien
                         << " (gain estimé = " << meilleur_gain_global << ")" << endl;
                    cout << "Nouseau Cout : " << cout_actuel << endl;
                    cout << "Nouseaux médoïdes : ";
                    for (int i = 0; i < k; i++) {
                        cout << medoides[i] << " ";
                    }
                    cout << endl << endl;
                }
            } else {
                // Rejeter l'échange - le gain local n'était pas représentatif
                medoides[echange_info[1]] = ancien;
                amelioration = false;

                if (rank == 0) {
                    cout << "Échange rejeté (pas d'amélioration globale)" << endl << endl;
                }
            }
        } else {
            if (rank == 0) {
                cout << "Aucune amélioration possible → Consergence !" << endl << endl;
            }
        }
    }
    
    // ===== AFFICHAGE FINAL =====

    if (rank == 0) {
        cout << "========================================" << endl;

        cout << "   PAM CONVERGÉ EN " << iteration << " ITÉRATIONS" << endl;

        cout << "========================================" << endl;
        cout << "Cout final : " << cout_actuel << endl;
        cout << "Médoïdes finaux : ";
        for (int i = 0; i < k; i++) {
            cout << medoides[i];
            if (i < k - 1) cout << ", ";
        }
        cout << endl << endl;

        // Affichage des clusters (seulement pour petits graphes)
        if (n < 25) {
            cout << "Clusters :" << endl;
            for (int cluster_idx = 0; cluster_idx < k; cluster_idx++) {
                cout << "  Cluster " << cluster_idx
                     << " (médoide " << medoides[cluster_idx] << ") : ";

                for (int sommet = 0; sommet < n; sommet++) {
                    int min_dist = INT_MAX;
                    int medoide_proche_idx = -1;

                    for (int m = 0; m < k; m++) {
                        int dist = D[sommet * n + medoides[m]];
                        if (dist < min_dist) {
     
                            min_dist = dist;
                            medoide_proche_idx = m;
                        }
                    }

                    if (medoide_proche_idx == cluster_idx) {
                        cout << sommet << " ";
                    }
                }
                cout << endl;
            }
        }
        cout << "========================================" << endl << endl;
    }
}

/**
 * 
 * 
 * 
 */