#include "FloydMPI.hpp"
#include <cmath>
#include <iostream>
#include <cstring>

using namespace std;

void distribute_blocks(int* D, int* local_D, int n, int b, int pid, int nprocs) {
    int grille = sqrt(nprocs);

    // Buffer temporaire réutilisable (UNE SEULE allocation)
    int* temp_block = new int[b * b];

    if (pid == 0) {
        // Processus 0 : envoyer les blocs à tous les autres
        for (int dest = 0; dest < nprocs; dest++) {
            // Position du processus dest dans la grille
            int dest_row = dest / grille;
            int dest_col = dest % grille;

            // Extraire le bloc de D (optimisé)
            for (int i = 0; i < b; i++) {
                int global_i = dest_row * b + i;
                std::memcpy(&temp_block[i * b], &D[global_i * n + dest_col * b], b * sizeof(int));
            }

            // Envoyer ou copier
            if (dest == 0) {
                // Copie pour moi-même
                std::memcpy(local_D, temp_block, b * b * sizeof(int));
            } else {
                // Envoyer au processus dest
                MPI_Send(temp_block, b * b, MPI_INT, dest, 0, MPI_COMM_WORLD);
            }
        }
    } else {
        // Recevoir mon bloc
        MPI_Recv(local_D, b * b, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }

    delete[] temp_block;
}

void gather_blocks(int* D, int* local_D, int n, int b, int pid, int nprocs) {
    int grille = sqrt(nprocs);

    // Buffer temporaire réutilisable (UNE SEULE allocation)
    int* temp_block = new int[b * b];

    if (pid == 0) {
        // Processus 0 : recevoir les blocs de tous les autres
        for (int source = 0; source < nprocs; source++) {
            if (source == 0) {
                // Mon propre bloc
                std::memcpy(temp_block, local_D, b * b * sizeof(int));
            } else {
                // Recevoir du processus source
                MPI_Recv(temp_block, b * b, MPI_INT, source, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
            }

            // Position du bloc dans la grille
            int source_row = source / grille;
            int source_col = source % grille;

            // Replacer dans D (optimisé avec memcpy)
            for (int i = 0; i < b; i++) {
                int global_i = source_row * b + i;
                std::memcpy(&D[global_i * n + source_col * b], &temp_block[i * b], b * sizeof(int));
            }
        }
    } else {
        // Envoyer mon bloc
        MPI_Send(local_D, b * b, MPI_INT, 0, 0, MPI_COMM_WORLD);
    }

    delete[] temp_block;
}



void compute_floyd_block(int* local_D, int* row_buffer, int* col_buffer,
                         int b, int k_local) {

    // Pour chaque élément (i,j) du bloc
    for (int i = 0; i < b; i++) {
        for (int j = 0; j < b; j++) {
            // Formule de Floyd : d[i][j] = min(d[i][j], d[i][k] + d[k][j])
            // row_buffer[i*b + k_local] = d[i][k]
            // col_buffer[k_local*b + j] = d[k][j]

            int via_k = row_buffer[i * b + k_local] + col_buffer[k_local * b + j];

            if (local_D[i * b + j] > via_k) {
                local_D[i * b + j] = via_k;
            }
        }
    }
}


/**
 * @brief Exécuter l'algorithme de Floyd parallèle (VERSION CORRIGÉE PAR BLOCS)
 */
void floyd_parallel(int* local_D, int n, int b, int ma_ligne, int ma_collone,
                    MPI_Comm row_comm, MPI_Comm col_comm) {

    int num_blocs = n / b;  // Nombre de blocs dans chaque dimension

    // Allocation des buffers pour les broadcasts
    int* bloc_diag = new int[b * b];   // Pour le bloc diagonal D[k,k]
    int* bloc_row_k = new int[b * b];  // Pour D[i,k] (colonne k de blocs)
    int* bloc_col_k = new int[b * b];  // Pour D[k,j] (ligne k de blocs)

    // Boucle sur les BLOCS (pas sur chaque élément k)
    for (int k_bloc = 0; k_bloc < num_blocs; k_bloc++) {

        // ====================================================================
        // PHASE 1 : Mettre à jour le bloc DIAGONAL D[k,k]
        // ====================================================================
        if (ma_ligne == k_bloc && ma_collone == k_bloc) {
            // Je suis le bloc diagonal : je me mets à jour moi-même
            for (int k = 0; k < b; k++) {
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int via_k = local_D[i*b + k] + local_D[k*b + j];
                        if (local_D[i*b + j] > via_k) {
                            local_D[i*b + j] = via_k;
                        }
                    }
                }
            }
        }

        // Broadcast du bloc diagonal à tout le monde
        if (ma_ligne == k_bloc && ma_collone == k_bloc) {
            std::memcpy(bloc_diag, local_D, b * b * sizeof(int));
        }
        int root_proc = k_bloc * num_blocs + k_bloc;
        MPI_Bcast(bloc_diag, b * b, MPI_INT, root_proc, MPI_COMM_WORLD);

        // ====================================================================
        // PHASE 2 : Mettre à jour ligne k et colonne k (SIMULTANÉMENT)
        // ====================================================================
        if (ma_ligne == k_bloc && ma_collone != k_bloc) {
            // Je suis sur la ligne k : mise à jour avec le bloc diagonal
            for (int k = 0; k < b; k++) {
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int via_k = bloc_diag[i*b + k] + local_D[k*b + j];
                        if (local_D[i*b + j] > via_k) {
                            local_D[i*b + j] = via_k;
                        }
                    }
                }
            }
        }

        if (ma_collone == k_bloc && ma_ligne != k_bloc) {
            // Je suis sur la colonne k : mise à jour avec le bloc diagonal
            for (int k = 0; k < b; k++) {
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int via_k = local_D[i*b + k] + bloc_diag[k*b + j];
                        if (local_D[i*b + j] > via_k) {
                            local_D[i*b + j] = via_k;
                        }
                    }
                }
            }
        }

        // ====================================================================
        // PHASE 3 : Broadcast ligne k et colonne k
        // ====================================================================

        // Broadcast dans la LIGNE pour obtenir D[i,k]
        // Les processus de la colonne k envoient leur bloc à leur ligne
        if (ma_collone == k_bloc) {
            std::memcpy(bloc_row_k, local_D, b * b * sizeof(int));
        }
        MPI_Bcast(bloc_row_k, b * b, MPI_INT, k_bloc, row_comm);

        // Broadcast dans la COLONNE pour obtenir D[k,j]
        // Les processus de la ligne k envoient leur bloc à leur colonne
        if (ma_ligne == k_bloc) {
            std::memcpy(bloc_col_k, local_D, b * b * sizeof(int));
        }
        MPI_Bcast(bloc_col_k, b * b, MPI_INT, k_bloc, col_comm);

        // ====================================================================
        // PHASE 4 : Mise à jour de tous les autres blocs
        // ====================================================================
        if (ma_ligne != k_bloc && ma_collone != k_bloc) {
            // D[i,j] = min(D[i,j], D[i,k] + D[k,j])
            for (int k = 0; k < b; k++) {
                for (int i = 0; i < b; i++) {
                    for (int j = 0; j < b; j++) {
                        int via_k = bloc_row_k[i*b + k] + bloc_col_k[k*b + j];
                        if (local_D[i*b + j] > via_k) {
                            local_D[i*b + j] = via_k;
                        }
                    }
                }
            }
        }
    }

    // Libération des buffers
    delete[] bloc_diag;
    delete[] bloc_row_k;
    delete[] bloc_col_k;
}
