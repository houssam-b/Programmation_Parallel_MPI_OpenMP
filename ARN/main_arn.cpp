#include <iostream>
#include <string>
#include <vector>
#include <cmath>
#include <mpi.h>

#include "PropLecteur.hpp"
#include "ArnMPI.hpp"
#include "ForGraph.hpp"
#include "FloydMPI.hpp"
#include "PAM_MPI.hpp"
#include "Utils.hpp"

using namespace std;

int main(int argc, char* argv[]) {

    MPI_Init(&argc, &argv);

    int pid, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &pid);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    double t_total_start = MPI_Wtime();

    char* fichier_fa = argv[1];
    int epsilon = atoi(argv[2]);
    int b = atoi(argv[3]);
    int k = atoi(argv[4]);

    int grille = sqrt(nprocs);
    int ma_ligne = pid / grille;
    int ma_colonne = pid % grille;

    // AFFICHAGE CONFIGURATION
    if (pid == 0) {
        cout << "===========================================================" << endl;
        cout << "CLASSIFICATION DE SEQUENCES ARN PAR FLOYD + PAM PARALLELE" << endl << endl;
        cout << "===========================================================" << endl;
        cout << "Fichier        : " << fichier_fa << endl;
        cout << "Processus      : " << nprocs << endl;
        cout << "Grille         : " << grille << " x " << grille << endl;
        cout << "Epsilon        : " << epsilon << endl;
        cout << "Taille bloc    : " << b << " x " << b << endl;
        cout << "Clusters (k)   : " << k << endl;
        cout << "===========================================================" << endl;
    }

    // ETAPE 1 : LECTURE DES SEQUENCES ARN

    vector<string> sequences;
    int n = 0;

    if (pid == 0) {
        cout << "===========================================================" << endl;
        cout << "LECTURE DES SEQUENCES" << endl;

        sequences = Lecture(fichier_fa);
        n = sequences.size();

        cout << "Nombre de séquences : " << n << endl;
        cout << "Longueur des séquences : " << sequences[0].length() << endl;
        cout << "===========================================================" << endl;
        cout << endl;
        cout << endl;
    }

    // Broadcast du nombre de séquences
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);


    // Broadcast des séquences à tous les processus
    broadcast_sequences(sequences, n, pid);

    // CALCUL DE LA MATRICE DE HAMMING

    if (pid == 0) {
        cout << "========================================" << endl;
        cout << "   MATRICE DE HAMMING         " << endl;
        cout << "========================================" << endl;
        cout << "Calcul des distances de Hamming en paralléle..." << endl;
        cout << "Seuil epsilon : " << epsilon << endl << endl;
    }

    double t_hamming_start = MPI_Wtime();
    int* mat_adjacence = calculer_matrice_hamming_parallele(sequences, epsilon, pid, nprocs);
    double t_hamming_end = MPI_Wtime();

    if (pid == 0) {
        cout << "Matrice de Hamming calculée." << endl << endl;
        cout << "BENCHMARK: Hamming " << (t_hamming_end - t_hamming_start) << endl;
    }

    // FLOYD
    int* Dk = nullptr;

    if (pid == 0) {
        cout << "========================================" << endl;
        cout << "   ALGORITHME DE FLOYD        " << endl;
        cout << "========================================" << endl;

        Dk = InitDk(n, mat_adjacence);
        cout << "Matrice D^(-1) initialisée." << endl;
        cout << "Début de Floyd parallèle..." << endl << endl;
    }

    // ===== �TAPE 4 : FLOYD PARALL�LE =====

    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);

    // Allocation bloc local pour Floyd
    int* local_D = new int[b * b];

    double t_floyd_start = MPI_Wtime();

    // Distribution des blocs
    distribute_blocks(Dk, local_D, n, b, pid, nprocs);



    // Création des communicateurs pour Floyd
    MPI_Comm row_comm, col_comm;
    MPI_Comm_split(MPI_COMM_WORLD, ma_ligne, ma_colonne, &row_comm);
    MPI_Comm_split(MPI_COMM_WORLD, ma_colonne, ma_ligne, &col_comm);

    // Exécution de Floyd paralléle
    floyd_parallel(local_D, n, b, ma_ligne, ma_colonne, row_comm, col_comm);

    // Rassemblement des blocs
    gather_blocks(Dk, local_D, n, b, pid, nprocs);

    double t_floyd_end = MPI_Wtime();

    if (pid == 0) {
        cout << "Floyd parallèle terminé." << endl << endl;
        cout << "BENCHMARK: Floyd " << (t_floyd_end - t_floyd_start) << endl;
    }

    // PAM PARALLELE
    if (pid == 0) {
        cout << "========================================" << endl;
        cout << "CLUSTERING PAM" << endl;
        cout << "========================================" << endl;
    }

    // Allouer Dk pour tous les processus (n�cessaire pour PAM)
    if (pid != 0) {
        Dk = new int[n * n];
    }

    // Broadcast de la matrice Dk à tous
    MPI_Bcast(Dk, n * n, MPI_INT, 0, MPI_COMM_WORLD);

    // Allouer le tableau des médoides
    int* medoides = new int[k];

    double t_pam_start = MPI_Wtime();
    // Exécuter PAM parall�le
    PAM_parallele(Dk, n, k, medoides, pid, nprocs);
    double t_pam_end = MPI_Wtime();

    if (pid == 0) {
        cout << "BENCHMARK: PAM " << (t_pam_end - t_pam_start) << endl;
    }

    // ===== AFFICHAGE FINAL =====

    if (pid == 0) {
        cout << "================================================================================" << endl;
        cout << "   CLASSIFICATION TERMINEE                                                      " << endl;
        cout << "================================================================================" << endl;
        cout << "Les " << n << " séquences ARN ont été classifiées en " << k << " clusters." << endl;
        cout << endl;
        cout << "Médoides finaux (indices des séquences représentatives) :" << endl<< endl;
        for (int i = 0; i < k; i++) {
            cout << "  Cluster " << i << " : Séquence " << medoides[i] << endl;
        }
        cout << "================================================================================" << endl;
    }

    // ===== NETTOYAGE =====

    delete[] local_D;
    delete[] Dk;
    delete[] medoides;

    if (pid == 0 && mat_adjacence != nullptr) {
        delete[] mat_adjacence;
    }

    MPI_Comm_free(&row_comm);
    MPI_Comm_free(&col_comm);

    double t_total_end = MPI_Wtime();

    if (pid == 0) {
        cout << endl;
        cout << "BENCHMARK: Total " << (t_total_end - t_total_start) << endl;
        cout << endl << "Programme terminé avec succés !" << endl;
    }

    MPI_Finalize();
    return 0;
}
