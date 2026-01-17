#ifndef FORGRAPH_HPP
#define FORGRAPH_HPP

#include <iostream>
#include <graphviz/cgraph.h>
#include <map>
#include <vector>

#define INF 1000

using namespace std;

// Initialise la matrice D^(-1) pour Floyd
int* InitDk(int nb_nodes, int* mat_adjacence);

#endif