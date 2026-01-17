#include <iostream>
#include <vector>
#include <string>
#include <chrono>
#include <iomanip>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "NeedlemanWunsch.hpp"
#include "PropLecteur.hpp"

using namespace std;

/**
 * @brief Calcule la matrice de scores avec OpenMP
 */
vector<vector<int>> calculer_matrice_scores_openmp(const vector<string>& sequences) {
    int n = sequences.size();
    vector<vector<int>> matrice_scores(n, vector<int>(n, 0));

    cout << "Calcul de la matrice de scores avec OpenMP (taille " << n << "x" << n << ")" << endl;

    // Paralléliser la boucle externe (chaque ligne indépendante)
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            matrice_scores[i][j] = needleman_wunsch(sequences[i], sequences[j]);
        }

        // Afficher la progression (thread-safe avec critical)
        #pragma omp critical
        {
            if ((i + 1) % (n / 10) == 0 || i == n - 1) {
                cout << "Progression : " << (i + 1) << "/" << n << " lignes calculées" << endl;
            }
        }
    }

    return matrice_scores;
}

int main(int argc, char** argv) {

    // Vérifier les arguments
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <fichier.fa> [nombre_threads]" << endl;
        cerr << "Exemple: " << argv[0] << " ../ARN/dataset_500seq.fa 8" << endl;
        cerr << "Si nombre_threads n'est pas spécifié, utilise tous les threads disponibles" << endl;
        return 1;
    }

    string filename = argv[1];

    // Définir le nombre de threads pour la version parallèle
    int num_threads = 0;
    #ifdef _OPENMP
    if (argc >= 3) {
        num_threads = stoi(argv[2]);
        omp_set_num_threads(num_threads);
    } else {
        num_threads = omp_get_max_threads();
    }
    #endif

    cout << "========================================" << endl;
    cout << "   NEEDLEMAN-WUNSCH - COMPARAISON" << endl;
    cout << "========================================" << endl;
    cout << endl;

    // Lire les séquences
    cout << "Lecture du fichier " << filename << "..." << endl;
    vector<string> sequences = Lecture(filename);

    if (sequences.empty()) {
        cerr << "Erreur : aucune séquence trouvée dans le fichier" << endl;
        return 1;
    }

    cout << "Nombre de séquences lues : " << sequences.size() << endl;
    cout << "Longueur de la première séquence : " << sequences[0].length() << endl;
    cout << endl;

    // ========== VERSION SÉQUENTIELLE ==========
    cout << "========================================" << endl;
    cout << "   VERSION SÉQUENTIELLE" << endl;
    cout << "========================================" << endl;

    auto start_seq = chrono::high_resolution_clock::now();
    vector<vector<int>> matrice_seq = calculer_matrice_scores_sequentiel(sequences);
    auto end_seq = chrono::high_resolution_clock::now();
    chrono::duration<double> elapsed_seq = end_seq - start_seq;

    // Calculer statistiques séquentiel
    int n = sequences.size();
    int min_score_seq = matrice_seq[0][0];
    int max_score_seq = matrice_seq[0][0];
    long long sum_seq = 0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            min_score_seq = min(min_score_seq, matrice_seq[i][j]);
            max_score_seq = max(max_score_seq, matrice_seq[i][j]);
            sum_seq += matrice_seq[i][j];
        }
    }
    double moyenne_seq = (double)sum_seq / (n * n);

    cout << endl;
    cout << "Score minimum : " << min_score_seq << endl;
    cout << "Score maximum : " << max_score_seq << endl;
    cout << "Score moyen   : " << fixed << setprecision(2) << moyenne_seq << endl;
    cout << "Temps d'exécution : " << fixed << setprecision(6) << elapsed_seq.count() << " secondes" << endl;
    cout << endl;

    // ========== VERSION OPENMP ==========
    cout << "========================================" << endl;
    cout << "   VERSION OPENMP" << endl;
    cout << "========================================" << endl;
    #ifdef _OPENMP
    cout << "Nombre de threads : " << num_threads << endl;
    #else
    cout << "OpenMP n'est pas activé - exécution séquentielle" << endl;
    #endif
    cout << endl;

    auto start_omp = chrono::high_resolution_clock::now();
    vector<vector<int>> matrice_omp = calculer_matrice_scores_openmp(sequences);
    auto end_omp = chrono::high_resolution_clock::now();
    chrono::duration<double> elapsed_omp = end_omp - start_omp;

    // Calculer statistiques OpenMP
    int min_score_omp = matrice_omp[0][0];
    int max_score_omp = matrice_omp[0][0];
    long long sum_omp = 0;

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            min_score_omp = min(min_score_omp, matrice_omp[i][j]);
            max_score_omp = max(max_score_omp, matrice_omp[i][j]);
            sum_omp += matrice_omp[i][j];
        }
    }
    double moyenne_omp = (double)sum_omp / (n * n);

    cout << endl;
    cout << "Score minimum : " << min_score_omp << endl;
    cout << "Score maximum : " << max_score_omp << endl;
    cout << "Score moyen   : " << fixed << setprecision(2) << moyenne_omp << endl;
    cout << "Temps d'exécution : " << fixed << setprecision(6) << elapsed_omp.count() << " secondes" << endl;
    cout << endl;

    // ========== COMPARAISON ==========
    cout << "========================================" << endl;
    cout << "   COMPARAISON DES PERFORMANCES" << endl;
    cout << "========================================" << endl;
    cout << endl;
    cout << "Temps séquentiel : " << fixed << setprecision(6) << elapsed_seq.count() << " s" << endl;
    cout << "Temps OpenMP     : " << fixed << setprecision(6) << elapsed_omp.count() << " s" << endl;
    cout << endl;

    double speedup = elapsed_seq.count() / elapsed_omp.count();
    cout << "Speedup          : " << fixed << setprecision(2) << speedup << "x" << endl;
    cout << endl;

    // Vérifier que les résultats sont identiques
    bool identique = true;
    for (int i = 0; i < n && identique; i++) {
        for (int j = 0; j < n && identique; j++) {
            if (matrice_seq[i][j] != matrice_omp[i][j]) {
                identique = false;
            }
        }
    }

    if (identique) {
        cout << "Les résultats sont identiques entre les deux versions" << endl;
    } else {
        cout << "ATTENTION : Les résultats diffèrent entre les deux versions !" << endl;
    }

    cout << endl;
    cout << "========================================" << endl;

    return 0;
}
