#ifndef NEEDLEMAN_WUNSCH_HPP
#define NEEDLEMAN_WUNSCH_HPP

#include <string>
#include <vector>

using namespace std;

/**
 * @brief Parametres de score pour l'alignement
 */
const int MATCH = 1;        ///< Score pour un matcj
const int MISMATCH = -1;    ///< Penalite pour un missmatch
const int GAP_OPEN = -3;    ///< Penalite pour l'ouverture d'un gap
const int GAP_EXTEND = -1;  ///< Penalite pour l'extension d'un gap

/**
 * @brief Calcule le score d'alignement optimal entre deux sequences
 *
 * Cette fonction utilise l'algorithme de Needleman-Wunsch avec penalites affines
 * pour calculer le meilleur score d'alignement global entre deux sequences.
 *
 * @param seq1 Premiere sequence a aligner
 * @param seq2 Deuxieme sequence a aligner
 * @return Score optimal d'alignement entre les deux sequences
 */
int needleman_wunsch(const string& seq1, const string& seq2);

/**
 * @brief Calcule la matrice de scores pour toutes les paires de sequences (version sequentielle)
 *
 * Cette fonction calcule une matrice n x n ou chaque element (i,j) contient le score
 * d'alignement entre la sequence i et la sequence j. Le calcul est fait de maniere
 * sequentielle sans parallelisation.
 *
 * @param sequences Vecteur contenant toutes les sequences a comparer
 * @return Matrice n x n des scores d'alignement
 */
vector<vector<int>> calculer_matrice_scores_sequentiel(const vector<string>& sequences);

#endif
