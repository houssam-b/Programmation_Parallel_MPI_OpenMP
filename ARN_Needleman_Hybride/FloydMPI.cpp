#include "FloydMPI.hpp"
#include <cmath>
#include <climits>
#include <iostream>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

/**
 * @brief Distribue les blocs de la matrice aux processus en grille 2D
 * @param D Matrice globale (sur proc 0)
 * @param local_D Bloc local à recevoir
 * @param n Taille de la matrice
 * @param b Taille d'un bloc
 * @param pid Rang du processus
 * @param nprocs Nombre total de processus
 */
void distribute_blocks(int* D, int* local_D, int n, int b, int pid, int nprocs) {
    int grille = sqrt(nprocs);
    int* temp_block = new int[b * b];

    if (pid == 0) {
        for (int dest = 0; dest < nprocs; dest++) {
            int dest_row = dest / grille;
            int dest_col = dest % grille;

            // Extraire le bloc correspondant
            for (int i = 0; i < b; i++) {
                int global_i = dest_row * b + i;
                std::memcpy(&temp_block[i * b], &D[global_i * n + dest_col * b], b * sizeof(int));
            }

            if (dest == 0) {
                std::memcpy(local_D, temp_block, b * b * sizeof(int));
            } else {
                MPI_Send(temp_block, b * b, MPI_INT, dest, 0, MPI_COMM_WORLD);
            }
        }
    } else {
        MPI_Recv(local_D, b * b, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }

    delete[] temp_block;
}

/**
 * @brief Rassemble les blocs locaux vers la matrice globale (proc 0)
 * @param D Matrice globale (sur proc 0)
 * @param local_D Bloc local à envoyer
 * @param n Taille de la matrice
 * @param b Taille d'un bloc
 * @param pid Rang du processus
 * @param nprocs Nombre total de processus
 */
void gather_blocks(int* D, int* local_D, int n, int b, int pid, int nprocs) {
    int grille = sqrt(nprocs);
    int* temp_block = new int[b * b];

    if (pid == 0) {
        for (int source = 0; source < nprocs; source++) {
            if (source == 0) {
                std::memcpy(temp_block, local_D, b * b * sizeof(int));
            } else {
                MPI_Recv(temp_block, b * b, MPI_INT, source, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            }

            int source_row = source / grille;
            int source_col = source % grille;

            // Replacer dans la matrice globale
            for (int i = 0; i < b; i++) {
                int global_i = source_row * b + i;
                std::memcpy(&D[global_i * n + source_col * b], &temp_block[i * b], b * sizeof(int));
            }
        }
    } else {
        MPI_Send(local_D, b * b, MPI_INT, 0, 0, MPI_COMM_WORLD);
    }

    delete[] temp_block;
}

/**
 * @brief Algorithme de Floyd-Warshall parallèle par décomposition 2D en blocs
 * @param local_D Bloc local de la matrice des distances
 * @param n Taille de la matrice complète
 * @param b Taille d'un bloc
 * @param ma_ligne Position ligne du processus dans la grille
 * @param ma_collone Position colonne du processus dans la grille
 * @param row_comm Communicateur pour la ligne
 * @param col_comm Communicateur pour la colonne
 */
void floyd_parallel(int* local_D, int n, int b, int ma_ligne, int ma_collone,
                    MPI_Comm row_comm, MPI_Comm col_comm) {

    int num_blocs = n / b;
    int* bloc_diag = new int[b * b];
    int* bloc_row_k = new int[b * b];
    int* bloc_col_k = new int[b * b];

    for (int k_bloc = 0; k_bloc < num_blocs; k_bloc++) {

        // Phase 1: Mise à jour du bloc diagonal
        if (ma_ligne == k_bloc && ma_collone == k_bloc) {
            for (int k = 0; k < b; k++) {
                // Paralléliser la boucle i avec OpenMP
                #pragma omp parallel for collapse(2)
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int val1 = local_D[i*b + k];
                        int val2 = local_D[k*b + j];
                        if (val1 != 1000 && val2 != 1000) {
                            int via_k = val1 + val2;
                            if (local_D[i*b + j] > via_k) {
                                local_D[i*b + j] = via_k;
                            }
                        }
                    }
                }
            }
        }

        // Broadcast du bloc diagonal
        if (ma_ligne == k_bloc && ma_collone == k_bloc) {
            std::memcpy(bloc_diag, local_D, b * b * sizeof(int));
        }
        int root_proc = k_bloc * num_blocs + k_bloc;
        MPI_Bcast(bloc_diag, b * b, MPI_INT, root_proc, MPI_COMM_WORLD);

        // Phase 2: Mise à jour ligne k et colonne k
        if (ma_ligne == k_bloc && ma_collone != k_bloc) {
            for (int k = 0; k < b; k++) {
                #pragma omp parallel for collapse(2)
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int val1 = bloc_diag[i*b + k];
                        int val2 = local_D[k*b + j];
                        if (val1 != 1000 && val2 != 1000) {
                            int via_k = val1 + val2;
                            if (local_D[i*b + j] > via_k) {
                                local_D[i*b + j] = via_k;
                            }
                        }
                    }
                }
            }
        }

        if (ma_collone == k_bloc && ma_ligne != k_bloc) {
            for (int k = 0; k < b; k++) {
                #pragma omp parallel for collapse(2)
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int val1 = local_D[i*b + k];
                        int val2 = bloc_diag[k*b + j];
                        if (val1 != 1000 && val2 != 1000) {
                            int via_k = val1 + val2;
                            if (local_D[i*b + j] > via_k) {
                                local_D[i*b + j] = via_k;
                            }
                        }
                    }
                }
            }
        }

        // Phase 3: Broadcast ligne k et colonne k
        if (ma_collone == k_bloc) {
            std::memcpy(bloc_row_k, local_D, b * b * sizeof(int));
        }
        MPI_Bcast(bloc_row_k, b * b, MPI_INT, k_bloc, row_comm);

        if (ma_ligne == k_bloc) {
            std::memcpy(bloc_col_k, local_D, b * b * sizeof(int));
        }
        MPI_Bcast(bloc_col_k, b * b, MPI_INT, k_bloc, col_comm);

        // Phase 4: Mise à jour de tous les autres blocs
        if (ma_ligne != k_bloc && ma_collone != k_bloc) {
            for (int k = 0; k < b; k++) {
                #pragma omp parallel for collapse(2)
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int val1 = bloc_row_k[i*b + k];
                        int val2 = bloc_col_k[k*b + j];
                        if (val1 != 1000 && val2 != 1000) {
                            int via_k = val1 + val2;
                            if (local_D[i*b + j] > via_k) {
                                local_D[i*b + j] = via_k;
                            }
                        }
                    }
                }
            }
        }
    }

    delete[] bloc_diag;
    delete[] bloc_row_k;
    delete[] bloc_col_k;
}
