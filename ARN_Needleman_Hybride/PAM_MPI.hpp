#ifndef PAM_MPI_HPP
#define PAM_MPI_HPP

#include <mpi.h>

/**
 * @brief Initialiser k médoides aléatoires
 * P0 choisit, puis broadcast à tous
 */
void initialiser_medoides(int* medoides, int n, int k, int rank);

/**
 * @brief Vérifier si un sommet est un médoïde
 */
bool est_medoide(int sommet, int* medoides, int k);

/**
 * @brief Calculer le coût total en parallèle
 * Chaque processus calcule pour une partie des sommets
 */
double calculer_cout_parallele(int* D, int n, int* medoides, int k, 
                                int rank, int nprocs);

/**
 * @brief Algorithme PAM parallèle
 */
void PAM_parallele(int* D, int n, int k, int* medoides, 
                   int rank, int nprocs);

/**
 * @brief Afficher les résultats du clustering
 */
void afficher_clusters(int* D, int n, int* medoides, int k);

#endif