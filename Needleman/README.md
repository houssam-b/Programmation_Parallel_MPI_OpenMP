# Needleman-Wunsch avec OpenMP

Comparaison des performances entre version séquentielle et parallèle (OpenMP) de l'algorithme de Needleman-Wunsch pour l'alignement de séquences ARN.

## 📋 Prérequis

- Compilateur C++ avec support C++11
- OpenMP

## 🔨 Compilation

```bash
make
```

Pour tout recompiler :
```bash
make rebuild
```

Pour nettoyer :
```bash
make clean
```

## 🚀 Exécution

### Syntaxe générale :
```bash
./main <fichier.fa> [nombre_threads]
```

**Paramètres** :
- `fichier.fa` : Fichier FASTA contenant les séquences ARN
- `nombre_threads` : Nombre de threads OpenMP (optionnel, par défaut : tous les threads disponibles)

### Exemples :

**Avec 500 séquences (8 threads) :**
```bash
./main dataset_500seq.fa 8
```

**Avec 500 séquences (tous les threads disponibles) :**
```bash
./main dataset_500seq.fa
```

**Avec 2000 séquences :**
```bash
./main dataset_2000seq.fa 
```

## 📊 Sortie

Le programme affiche :
- Temps d'exécution de la version séquentielle
- Temps d'exécution de la version OpenMP
- **Speedup** (accélération)
- Vérification que les résultats sont identiques

## 📁 Structure des fichiers

```
Needleman/
├── main.cpp                # Programme principal avec comparaison
├── NeedlemanWunsch.cpp     # Algorithme de Needleman-Wunsch
├── NeedlemanWunsch.hpp     # En-tête
├── PropLecteur.cpp         # Lecture de fichiers FASTA
├── PropLecteur.hpp         # En-tête
├── Makefile                # Compilation
└── README.md               # Ce fichier
```

