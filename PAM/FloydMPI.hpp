#ifndef FLOYDMPI_HPP
#define FLOYDMPI_HPP

#include <mpi.h>

/**
 * @brief Distribuer les blocs de la matrice D aux processus
 * 
 * @param D Matrice complète (seulement sur rank 0)
 * @param local_D Bloc local que ce processus recevra
 * @param n Nombre de sommets
 * @param b Taille d'un bloc
 * @param rank Rang du processus
 * @param nprocs Nombre total de processus
 */
void distribute_blocks(int* D, int* local_D, int n, int b, int rank, int nprocs);

/**
 * @brief Rassembler tous les blocs locaux sur le processus 0
 * 
 * @param D Matrice complète (sera remplie sur rank 0)
 * @param local_D Bloc local de ce processus
 * @param n Nombre de sommets
 * @param b Taille d'un bloc
 * @param rank Rang du processus
 * @param nprocs Nombre total de processus
 */
void gather_blocks(int* D, int* local_D, int n, int b, int rank, int nprocs);

/**
 * @brief Calculer un bloc avec l'algorithme de Floyd
 * 
 * @param local_D Le bloc local à mettre à jour
 * @param row_buffer Le bloc de la ligne k (reçu par broadcast)
 * @param col_buffer Le bloc de la colonne k (reçu par broadcast)
 * @param b Taille du bloc
 * @param k_local Position locale de k dans le bloc (0 à b-1)
 */
void compute_floyd_block(int* local_D, int* row_buffer, int* col_buffer, int b, int k_local);

/**
 * @brief Exécuter l'algorithme de Floyd parallèle
 * 
 * @param local_D Le bloc local de ce processus
 * @param n Nombre total de sommets
 * @param b Taille d'un bloc
 * @param ma_ligne Ligne du processus dans la grille
 * @param ma_collone Colonne du processus dans la grille
 * @param row_comm Communicateur de ligne
 * @param col_comm Communicateur de colonne
 */
void floyd_parallel(int* local_D, int n, int b, int ma_ligne, int ma_collone, MPI_Comm row_comm, MPI_Comm col_comm);

                     
#endif