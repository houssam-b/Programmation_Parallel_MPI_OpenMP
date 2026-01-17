#include <iostream>
#include <string>
#include <vector>
#include <cmath>
#include <climits>
#include <mpi.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "PropLecteur.hpp"
#include "NeedlemanWunsch.hpp"
#include "ForGraph.hpp"
#include "FloydMPI.hpp"
#include "PAM_MPI.hpp"
#include "Utils.hpp"

using namespace std;

int main(int argc, char* argv[]) {

    // Init MPI avec threads
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int pid, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &pid);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    if (pid == 0) {
        if (provided < MPI_THREAD_FUNNELED) {
            cout << "Attention : support thread MPI insuffisant" << endl;
        }
    }

    double t_total_start = MPI_Wtime();

    // Verif arguments
    if (argc < 6) {
        if (pid == 0) {
            cerr << "Usage: mpirun -np <nprocs> " << argv[0]
                 << " <fichier.fa> <epsilon> <b> <k> <num_threads>" << endl;
            cerr << "Exemple: mpirun -np 4 " << argv[0]
                 << " ../ARN/dataset_500seq.fa 70 50 4 3" << endl;
            cerr << "  nprocs doit être un carré parfait (1, 4, 9, 16...)" << endl;
            cerr << "  epsilon : seuil de score Needleman-Wunsch" << endl;
            cerr << "  b : taille des blocs pour Floyd" << endl;
            cerr << "  k : nombre de clusters" << endl;
            cerr << "  num_threads : nombre de threads OpenMP par processus" << endl;
        }
        MPI_Finalize();
        return 1;
    }

    char* fichier_fa = argv[1];
    int epsilon = atoi(argv[2]);
    int b = atoi(argv[3]);
    int k = atoi(argv[4]);
    int num_threads = atoi(argv[5]);

    // Définir le nombre de threads OpenMP
    #ifdef _OPENMP
    omp_set_num_threads(num_threads);
    #endif

    int grille = sqrt(nprocs);
    int ma_ligne = pid / grille;
    int ma_colonne = pid % grille;

    // Vérifier que nprocs est un carré parfait
    if (grille * grille != nprocs && pid == 0) {
        cerr << "ERREUR : Le nombre de processus (" << nprocs
             << ") doit être un carré parfait !" << endl;
        MPI_Finalize();
        return 1;
    }

    // AFFICHAGE CONFIGURATION
    if (pid == 0) {
        cout << "\n=== Classification ARN (Hybride MPI+OpenMP) ===" << endl;
        cout << "Pipeline : Needleman-Wunsch -> Floyd -> PAM" << endl;
        cout << "\nConfiguration :" << endl;
        cout << "  Fichier : " << fichier_fa << endl;
        cout << "  Processus MPI : " << nprocs << " (" << grille << "x" << grille << ")" << endl;
        cout << "  Threads/processus : " << num_threads << endl;
        cout << "  Epsilon : " << epsilon << endl;
        cout << "  Taille bloc : " << b << "x" << b << endl;
        cout << "  Clusters : " << k << endl;
    }

    // ETAPE 1 : LECTURE DES SEQUENCES ARN

    vector<string> sequences;
    int n = 0;

    if (pid == 0) {
        cout << "\n=== Lecture des sequences ===" << endl;
        sequences = Lecture(fichier_fa);
        n = sequences.size();
        cout << "Nombre de sequences : " << n << endl;
    }

    // Broadcast du nombre de séquences
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);

    // Vérifier la compatibilité n, b, nprocs
    if (n % b != 0 && pid == 0) {
        cerr << "ATTENTION : n (" << n << ") n'est pas divisible par b (" << b << ")" << endl;
    }
    if ((n/b) * (n/b) != nprocs && pid == 0) {
        cerr << "ATTENTION : (n/b)² = " << ((n/b)*(n/b)) << " != nprocs (" << nprocs << ")" << endl;
    }

    // Broadcast des séquences à tous les processus
    if (pid != 0) {
        sequences.resize(n);
    }

    for (int i = 0; i < n; i++) {
        int taille = sequences[i].size();
        MPI_Bcast(&taille, 1, MPI_INT, 0, MPI_COMM_WORLD);

        if (pid != 0) {
            sequences[i].resize(taille);
        }

        MPI_Bcast(&sequences[i][0], taille, MPI_CHAR, 0, MPI_COMM_WORLD);
    } 

    // ETAPE 2 : CALCUL DE LA MATRICE NEEDLEMAN-WUNSCH (HYBRIDE MPI+OpenMP)

    int lignes_par_proc = n / nprocs;
    int debut = pid * lignes_par_proc;
    int nb_lignes_locales = lignes_par_proc;

    if (pid == 0) {
        cout << "\n=== Calcul matrice Needleman-Wunsch ===" << endl;
        cout << n << " sequences, " << nprocs << " processus, " << num_threads << " threads/proc" << endl;
    }

    // ===== ALLOCATION MÉMOIRE LOCALE =====
    int* matrice_locale = new int[nb_lignes_locales * n];

    // ===== CALCUL PARALLÈLE HYBRIDE (MPI + OpenMP) =====
    double t_needleman_start = MPI_Wtime();

    #pragma omp parallel for schedule(dynamic) num_threads(num_threads)
    for (int i = 0; i < nb_lignes_locales; i++) {
        int indice_global = debut + i;

        for (int j = 0; j < n; j++) {
            if (indice_global == j) {
                matrice_locale[i * n + j] = 0;
            } else {
                int score = needleman_wunsch(sequences[indice_global], sequences[j]);
                int max_score = sequences[indice_global].length();
                int distance = max_score - score;

                if (distance < epsilon) {
                    matrice_locale[i * n + j] = distance;
                } else {
                    matrice_locale[i * n + j] = 1000;
                }
            }
        }

        #pragma omp critical
        {
            if ((i + 1) % max(1, nb_lignes_locales / 10) == 0 || i == nb_lignes_locales - 1) {
                cout << "Processus " << pid << " : " << (i + 1) << "/" << nb_lignes_locales
                     << " lignes calculées" << endl;
            }
        }
    }

    double t_needleman_end = MPI_Wtime();
    cout << "Processus " << pid << " : temps de calcul = " << (t_needleman_end - t_needleman_start) << " s" << endl;

    // ===== RASSEMBLEMENT DES RÉSULTATS SUR PROCESSUS 0 (MPI) =====
    int* mat_adjacence = nullptr;

    if (pid == 0) {
        mat_adjacence = new int[n * n];

        for (int i = 0; i < nb_lignes_locales * n; i++) {
            mat_adjacence[i] = matrice_locale[i];
        }

        for (int source = 1; source < nprocs; source++) {
            int debut_source = source * lignes_par_proc;
            int nb_lignes_source = lignes_par_proc;

            MPI_Recv(
                mat_adjacence + (debut_source * n),
                nb_lignes_source * n,
                MPI_INT,
                source,
                0,
                MPI_COMM_WORLD,
                MPI_STATUS_IGNORE
            );
        }

        cout << "Matrice Needleman-Wunsch rassemblee." << endl;

    } else {
        MPI_Send(
            matrice_locale,
            nb_lignes_locales * n,
            MPI_INT,
            0,
            0,
            MPI_COMM_WORLD
        );
    }

    delete[] matrice_locale;

    if (pid == 0) {
        cout << "Temps Needleman-Wunsch : " << (t_needleman_end - t_needleman_start) << " s" << endl;
    }

    // ETAPE 3 : FLOYD-WARSHALL (HYBRIDE MPI+OpenMP)
    int* Dk = nullptr;

    if (pid == 0) {
        cout << "\n=== Algorithme de Floyd ===" << endl;
        Dk = InitDk(n, mat_adjacence);
        cout << "Matrice D^(-1) initialisee." << endl;
    }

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

    // Exécution de Floyd parallèle hybride (MPI+OpenMP)
    floyd_parallel(local_D, n, b, ma_ligne, ma_colonne, row_comm, col_comm);

    // Rassemblement des blocs
    gather_blocks(Dk, local_D, n, b, pid, nprocs);

    double t_floyd_end = MPI_Wtime();

    if (pid == 0) {
        cout << "Floyd termine. Temps : " << (t_floyd_end - t_floyd_start) << " s" << endl;
    }

    // ETAPE 4 : PAM PARALLELE (HYBRIDE MPI+OpenMP)
    if (pid == 0) {
        cout << "\n=== Clustering PAM ===" << endl;
    }

    // Allouer Dk pour tous les processus (nécessaire pour PAM)
    if (pid != 0) {
        Dk = new int[n * n];
    }

    // Broadcast de la matrice Dk à tous
    MPI_Bcast(Dk, n * n, MPI_INT, 0, MPI_COMM_WORLD);

    // Allouer le tableau des médoïdes
    int* medoides = new int[k];

    double t_pam_start = MPI_Wtime();
    // Exécuter PAM parallèle hybride (MPI+OpenMP)
    PAM_parallele(Dk, n, k, medoides, pid, nprocs);
    double t_pam_end = MPI_Wtime();

    if (pid == 0) {
        cout << "PAM termine. Temps : " << (t_pam_end - t_pam_start) << " s" << endl;
    }

    // AFFICHAGE FINAL

    if (pid == 0) {
        cout << "\n=== Classification terminee ===" << endl;
        cout << n << " sequences classifiees en " << k << " clusters." << endl;
        cout << "\nMedoides finaux :" << endl;
        for (int i = 0; i < k; i++) {
            cout << "  Cluster " << i << " : Sequence " << medoides[i] << endl;
        }
    }

    // NETTOYAGE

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
        cout << "\n=== Temps d'execution ===" << endl;
        cout << fixed << setprecision(5);
        cout << "Needleman-Wunsch : " << (t_needleman_end - t_needleman_start) << " s" << endl;
        cout << "Floyd            : " << (t_floyd_end - t_floyd_start) << " s" << endl;
        cout << "PAM              : " << (t_pam_end - t_pam_start) << " s" << endl;
        cout << "TOTAL            : " << (t_total_end - t_total_start) << " s" << endl;
        cout << "\nProgramme termine." << endl;
    }

    MPI_Finalize();
    return 0;
}
