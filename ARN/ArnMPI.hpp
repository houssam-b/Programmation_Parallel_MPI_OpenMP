#ifndef ARN_MPI_HPP
#define ARN_MPI_HPP

#include <vector>
#include <string>
#include <mpi.h>

using namespace std;

/**
 * @brief Calcule la distance de Hamming entre deux séquences
 * @param seq1 1er séquence ARN
 * @param seq2 2eme séquence ARN
 * @return Distance de Hamming (nombre de positions différentes)
 */
int hammingDistance(const string& seq1, const string& seq2);

/**
 * @brief Calculer la matrice d'adjacence en parallèle
 * @param sequences Toutes les séquences ARN
 * @param epsilon Seuil de distance (arête créée si distance < epsilon)
 * @param rank Rang du processus MPI
 * @param nprocs Nombre total de processus
 * @return Matrice d'adjacence (allouée dynamiquement sur processus 0)
 */
int* calculer_matrice_hamming_parallele(
    const vector<string>& sequences,
    int epsilon,
    int rank,
    int nprocs
);

/**
 * @brief Broadcast d'un vecteur de strings via MPI
 * @param sequences Vecteur à broadcaster (rempli sur rank 0, reçu sur les autres)
 * @param n Nombre de séquences
 * @param rank Rang du processus
 */
void broadcast_sequences(vector<string>& sequences, int n, int rank);

#endif