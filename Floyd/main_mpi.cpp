#include <iostream>
#include <string>
#include <map>
#include <cmath>
#include <mpi.h>

#include "Utils.hpp"
#include "ForGraph.hpp"
#include "FloydMPI.hpp"

using namespace std;

int main(int argc, char* argv[]) {
    // Initialisation MPI
    MPI_Init(&argc, &argv);

    int pid, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &pid);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    double t_total_start = MPI_Wtime();

    // ===== VÉRIFICATION ARGUMENTS =====
    if (argc != 3) {
        if (pid == 0) {
            cout << "Usage : mpirun -np X ./main_mpi fichier.dot taille_bloc" << endl;
            cout << "Exemple : mpirun -np 4 ./main_mpi graphe.dot 4" << endl;
        }
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    char* graphe = argv[1];
    int b = atoi(argv[2]);

    int grille = sqrt(nprocs);
    int ma_ligne = pid / grille;
    int ma_collone = pid % grille;

    // Configuration
    if (pid == 0) {
        cout << "========================================" << endl;
        cout << "     FLOYD PARALLÈLE COMPLET            " << endl;
        cout << "========================================" << endl;
        cout << "Processus      : " << nprocs << endl;
        cout << "Grille         : " << grille << " x " << grille << endl;
        cout << "Taille bloc    : " << b << " x " << b << endl;
        cout << "========================================" << endl << endl;
    }

    // Lecture du graphe (pid 0 seulement)
    map<string, int> my_nodes;
    int nb_nodes = 0;
    int* mat_adjacence = nullptr;
    int* Dk = nullptr;

    if (pid == 0) {
        mat_adjacence = lectureGraphe(graphe, &nb_nodes, &my_nodes);

        cout << "Nombre de sommets : " << nb_nodes << endl << endl;

        // Afficher seulement pour les petits graphes
        if (nb_nodes < 25) {
            cout << "Matrice d'adjacence :" << endl;
            affichage(mat_adjacence, nb_nodes, nb_nodes, 4);
            cout << endl;
        }
        else cout << "Graphes trop grand pour afficher les matrices" << endl<< endl<< endl;

        Dk = InitDk(nb_nodes, mat_adjacence);

        if (nb_nodes < 25) {
            cout << "Matrice initiale D^(-1) :" << endl;
            affichage(Dk, nb_nodes, nb_nodes, 4);
            cout << endl;
        }
    }

    // Broadcast nb_nodes
    MPI_Bcast(&nb_nodes, 1, MPI_INT, 0, MPI_COMM_WORLD);

    int n = nb_nodes;

    // Allocation bloc local
    int* local_D = new int[b * b];

    if (pid == 0) {
        cout << "Début de Floyd parallèle..." << endl << endl;
    }

    // ===== DÉBUT DU TIMING =====
    double t_floyd_start = MPI_Wtime();

    // Création des communicateurs
    MPI_Comm row_comm, col_comm;
    MPI_Comm_split(MPI_COMM_WORLD, ma_ligne, ma_collone, &row_comm);
    MPI_Comm_split(MPI_COMM_WORLD, ma_collone, ma_ligne, &col_comm);

    // Distribution des blocs
    distribute_blocks(Dk, local_D, n, b, pid, nprocs);

    // Affichage des blocs locaux (seulement pour petits graphes)
    if (n < 25) {
        for (int r = 0; r < nprocs; r++) {
            if (pid == r) {
                cout << "----------------------------------------" << endl;
                cout << "Processus " << pid << " [" << ma_ligne << "][" << ma_collone << "]" << endl;
                affichage(local_D, b, b, 4);
                cout << "----------------------------------------" << endl;
            }
            MPI_Barrier(MPI_COMM_WORLD);
        }

        if (pid == 0) cout << endl;
    }

    // Exécution de Floyd parallèle
    floyd_parallel(local_D, n, b, ma_ligne, ma_collone, row_comm, col_comm);

    // Rassemblement des blocs
    gather_blocks(Dk, local_D, n, b, pid, nprocs);

    // ===== FIN DU TIMING =====
    double t_floyd_end = MPI_Wtime();

    if (pid == 0) {
        cout << "Floyd parallèle terminé." << endl << endl;
        cout << "BENCHMARK: Floyd " << (t_floyd_end - t_floyd_start) << endl;
    }

    // Affichage résultat final (seulement pour petits graphes)
    if (pid == 0) {
        if (n < 25) {
            cout << "================================================================================" << endl;
            cout << "RÉSULTAT : Matrice de distances" << endl;
            cout << "================================================================================" << endl;
            affichage(Dk, n, n, 4);
            cout << "================================================================================" << endl << endl;
        }

        cout << "✓ Floyd parallèle terminé avec succès !" << endl;

        delete[] mat_adjacence;
        delete[] Dk;
    }

    // Libération
    delete[] local_D;
    MPI_Comm_free(&row_comm);
    MPI_Comm_free(&col_comm);

    double t_total_end = MPI_Wtime();

    if (pid == 0) {
        cout << "BENCHMARK: Total " << (t_total_end - t_total_start) << endl;
    }

    MPI_Finalize();
    return 0;
}
