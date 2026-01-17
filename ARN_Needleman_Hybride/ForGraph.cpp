#include "ForGraph.hpp"

// Initialiser la matrice de distance D^(-1) pour Floyd
int* InitDk(int nb_nodes, int* mat_adjacence) {
    int* Dk = new int[nb_nodes*nb_nodes];

    for (int i = 0; i < nb_nodes; i++) {
        for (int j = 0; j < nb_nodes; j++) {
            if (i == j) {
                Dk[i*nb_nodes+j] = 0;
            } else if (mat_adjacence[i*nb_nodes+j] == 0) {
                Dk[i*nb_nodes+j] = INF;
            } else {
                Dk[i*nb_nodes+j] = mat_adjacence[i*nb_nodes+j];
            }
        }
    }

    return Dk;
}


