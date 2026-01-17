#include <iostream>
#include <string>
#include <map>
#include <vector>
#include <sys/time.h>

#include "Utils.hpp"
#include "ForGraph.hpp"

using namespace std;

// Fonction pour obtenir le temps en secondes
double get_time() {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + tv.tv_usec * 1e-6;
}

int main(int argc, char* argv[]) {

    if (argc != 2) {
        cout << "Usage : ./main fichier.dot (graphe au format dot)";
        return EXIT_FAILURE;
    }

    char* file_name = argv[1];

    map<string,int> my_nodes; // Dans le .dot les sommets sont désignés par un nom

    int nb_nodes;

    double t_total_start = get_time();

    int* mat_adjacence = lectureGraphe(file_name,&nb_nodes,&my_nodes);

    if (nb_nodes < 25) {
        cout << "Matrice d'adjacence :" << endl;
        affichage(mat_adjacence, nb_nodes, nb_nodes, 4);
        cout << endl;
    }
    else cout << "Graphe trop grand pour afficher les matrices ."<<endl<<endl;

    double t_floyd_start = get_time();
    int* Dk = MatDistance(nb_nodes, mat_adjacence);
    double t_floyd_end = get_time();

    if (nb_nodes < 25) {
        cout << "Matrice de distances :" << endl;
        affichage(Dk, nb_nodes, nb_nodes, 4);
        cout << endl;
    }

    double t_total_end = get_time();

    cout << "BENCHMARK: Floyd " << (t_floyd_end - t_floyd_start) << endl;
    cout << "BENCHMARK: Total " << (t_total_end - t_total_start) << endl;

    delete[] mat_adjacence;
    delete[] Dk;

    return 0;
}