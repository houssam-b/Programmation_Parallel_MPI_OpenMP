#ifndef PROP_LECTEUR_HPP
#define PROP_LECTEUR_HPP

#include <vector>
#include <string>

/**
 * @brief Lire un fichier FASTA (.fa) contenant des séquences ARN
 * @param file_name Chemin vers le fichier .fa
 * @return Vecteur de séquences ARN
 */
std::vector<std::string> Lecture(std::string file_name);

#endif