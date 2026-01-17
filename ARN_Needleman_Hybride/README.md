# Classification de séquences ARN - Version Hybride MPI+OpenMP

Pipeline complet : **Needleman-Wunsch → Floyd-Warshall → PAM**

## Prérequis

- MPI (OpenMPI ou MPICH)
- OpenMP
- Bibliothèque cgraph (graphviz)
- Compilateur C++ avec support C++11

## Compilation

```bash
make complet
```

Pour tout recompiler :
```bash
make rebuild
```

Pour nettoyer :
```bash
make clean
```

## Exécution

### Syntaxe générale :
```bash
mpirun -np <nprocs> ./main_complet <fichier.fa> <epsilon> <b> <k> <num_threads>
```

**Paramètres** :
- `nprocs` : Nombre de processus MPI (doit être un carré parfait : 1, 4, 9, 16...)
- `fichier.fa` : Fichier FASTA contenant les séquences ARN
- `epsilon` : Seuil de distance pour Needleman-Wunsch
- `b` : Taille des blocs pour Floyd (doit vérifier : (n/b)² = nprocs)
- `k` : Nombre de clusters souhaités
- `num_threads` : Nombre de threads OpenMP par processus

### Exemple avec 500 séquences :
```bash
mpirun -np 4 ./main_complet dataset_500seq.fa 70 250 4 3
```

Configuration : 4 processus MPI × 3 threads OpenMP = **12 workers**

### Exemple avec 2000 séquences :
```bash
mpirun -np 4 ./main_complet dataset_2000seq.fa 70 1000 4 3
```

Configuration : 4 processus MPI × 3 threads OpenMP = **12 workers**

## Architecture Hybride

## Structure des fichiers

```
ARN_Needleman_Hybride/
├── main_complet.cpp       # Pipeline complet (tout en un)
├── NeedlemanWunsch.cpp    # Algorithme de Needleman-Wunsch
├── FloydMPI.cpp           # Floyd-Warshall hybride MPI+OpenMP
├── PAM_MPI.cpp            # PAM hybride MPI+OpenMP
├── ForGraph.cpp           # Génération de graphe Graphviz
├── PropLecteur.cpp        # Lecture de fichiers FASTA
├── Utils.cpp              # Utilitaires (InitDk)
└── Makefile               # Compilation
```

## Notes importantes

1. **nprocs** doit être un carré parfait (1, 4, 9, 16, 25...)
2. **(n/b)²** doit être égal à **nprocs** pour Floyd
3. **n** (nombre de séquences) doit être divisible par **b**

Exemple : 500 séquences, b=250, nprocs=4 → (500/250)² = 4 
