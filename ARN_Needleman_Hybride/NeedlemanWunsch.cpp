#include "NeedlemanWunsch.hpp"
#include <iostream>
#include <algorithm>
#include <fstream>
#include <iomanip>

using namespace std;

/**
 * @brief Calcule le score d'alignement optimal entre deux sequences
 *
 * Utilise la programmation dynamique avec trois matrices :
 * - M : scores pour les appariements/desappariements
 * - Ix : scores pour les gaps verticaux
 * - Iy : scores pour les gaps horizontaux
 * 
 * @param seq1 Premiere sequence a aligner
 * @param seq2 Deuxieme sequence a aligner
 * @return Score optimal d'alignement
 */
int needleman_wunsch(const string& seq1, const string& seq2) {
    int n1 = seq1.length();
    int n2 = seq2.length();
    int largeur = n2 + 1;
    int taille = (n1 + 1) * largeur;

    // On utilise des tableaux 1D pour aller plus vite
    // M = score match/mismatch, Ix = gap vertical, Iy = gap horizontal
    vector<int> M(taille);
    vector<int> Ix(taille);
    vector<int> Iy(taille);

    const int NEG_INF = -100000;

    // Init case [0,0]
    M[0] = 0;
    Ix[0] = NEG_INF;
    Iy[0] = NEG_INF;

    // Init premiere ligne
    for (int j = 1; j <= n2; j++) {
        M[j] = NEG_INF;
        Ix[j] = NEG_INF;

        if (j == 1) {
            Iy[j] = GAP_OPEN;
        } else {
            Iy[j] = Iy[j-1] + GAP_EXTEND;
        }
    }

    // Init premiere colonne
    for (int i = 1; i <= n1; i++) {
        int idx = i * largeur;
        M[idx] = NEG_INF;
        Iy[idx] = NEG_INF;

        if (i == 1) {
            Ix[idx] = GAP_OPEN;
        } else {
            Ix[idx] = Ix[(i-1) * largeur] + GAP_EXTEND;
        }
    }

    // Remplissage de la matrice
    for (int i = 1; i <= n1; i++) {
        for (int j = 1; j <= n2; j++) {
            int idx = i * largeur + j;
            int idx_diag = (i-1) * largeur + (j-1);
            int idx_haut = (i-1) * largeur + j;
            int idx_gauche = i * largeur + (j-1);

            // Score pour M[i][j]
            int match_score;
            if (seq1[i-1] == seq2[j-1]) {
                match_score = MATCH;
            } else {
                match_score = MISMATCH;
            }
            M[idx] = max({M[idx_diag], Ix[idx_diag], Iy[idx_diag]}) + match_score;

            // Score pour Ix[i][j] (gap vertical)
            int open_gap = M[idx_haut] + GAP_OPEN;
            int extend_gap = Ix[idx_haut] + GAP_EXTEND;
            if (open_gap > extend_gap) {
                Ix[idx] = open_gap;
            } else {
                Ix[idx] = extend_gap;
            }

            // Score pour Iy[i][j] (gap horizontal)
            int open_gap2 = M[idx_gauche] + GAP_OPEN;
            int extend_gap2 = Iy[idx_gauche] + GAP_EXTEND;
            if (open_gap2 > extend_gap2) {
                Iy[idx] = open_gap2;
            } else {
                Iy[idx] = extend_gap2;
            }
        }
    }

    // Retourner le meilleur score final
    int idx_final = n1 * largeur + n2;
    return max({M[idx_final], Ix[idx_final], Iy[idx_final]});
}
