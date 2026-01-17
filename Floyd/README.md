# Floyd-Warshall Parallèle avec MPI

## Compilation

### Compilation simple

```bash
make
```

### Compilation séparée
```bash
make main        # Version séquentielle
make main_mpi    # Version parallèle
```

### Recompilation complète

```bash
make rebuild
```

### Nettoyage

```bash
make clean
```

---

## 🚀 Exécution

### Version séquentielle

```bash
./main <fichier.dot>
```

### Version parallèle

```bash
mpirun -np <nombre_processus> ./main_mpi <fichier.dot> <taille_bloc>
```

### Option importante

Si votre machine n'a pas assez de cœurs physiques, utilisez `--oversubscribe` :

```bash
mpirun --oversubscribe -np 16 ./main_mpi Graphes/graphe.dot 256
```

---

## 📊 Paramètres et contraintes

### 1. Nombre de processus (nprocs)

**Contrainte :** Doit être un **carré parfait**

```
nprocs ∈ {1, 4, 9, 16, 25, 36, 49, 64, 81, 100, 121, 144, ...}
```

**Raison :** Le programme utilise une grille 2D de processus : `grille = sqrt(nprocs)`

### 2. Taille de bloc (b)

**Contrainte :** `n = grille × b`

**IMPORTANT :** Le nombre de sommets `n` **doit être divisible** par `√nprocs`

**Formule de calcul :**
```
b = n / √nprocs
```

**Exemple :**
- Pour n=1024 sommets et 4 processus : `b = 1024 / √4 = 1024 / 2 = 512` ✓
- Pour n=1024 sommets et 9 processus : `b = 1024 / √9 = 1024 / 3 ≈ 341` ✓
- Pour n=8 sommets et 9 processus : `b = 8 / √9 = 8 / 3 ≈ 2.67` ✗ (invalide!)

**Si n n'est pas divisible par √nprocs, le programme causera une erreur de segmentation.**

---

## 📝 Exemples d'exécution

### Graphe PetitExemple.dot (8 sommets)

**Version séquentielle :**
```bash
./main Graphes/PetitExemple.dot
```

**Version parallèle :**
```bash
# 4 processus (grille 2×2, bloc 4×4)
mpirun -np 4 ./main_mpi Graphes/PetitExemple.dot 4

# 9 processus - Impossible (8 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 2×2)
mpirun --oversubscribe -np 16 ./main_mpi Graphes/PetitExemple.dot 2
```

---

### Graphe Exemple2.dot (20 sommets)

**Version séquentielle :**
```bash
./main Graphes/Exemple2.dot
```

**Version parallèle :**
```bash
# 4 processus (grille 2×2, bloc 10×10)
mpirun -np 4 ./main_mpi Graphes/Exemple2.dot 10

# 9 processus - Impossible (20 n'est pas divisible par 3)
# 16 processus (grille 4×4, bloc 5×5)
mpirun --oversubscribe -np 16 ./main_mpi Graphes/Exemple2.dot 5
```

---

### Graphe large_graph_1024.dot (1024 sommets)

**Version séquentielle :**
```bash
./main Graphes/large_graph_1024.dot
```

**Version parallèle :**
```bash
# 4 processus (grille 2×2, bloc 512×512)
mpirun -np 4 ./main_mpi Graphes/large_graph_1024.dot 512

# 9 processus - Impossible (1024 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 256×256)
mpirun --oversubscribe -np 16 ./main_mpi Graphes/large_graph_1024.dot 256
```

---

### Graphe large_graph_4096.dot (4096 sommets)

**Version séquentielle :**
```bash
./main Graphes/large_graph_4096.dot
```

**Version parallèle :**
```bash
# 4 processus (grille 2×2, bloc 2048×2048)
mpirun -np 4 ./main_mpi Graphes/large_graph_4096.dot 2048

# 9 processus - Impossible (4096 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 1024×1024)
mpirun --oversubscribe -np 16 ./main_mpi Graphes/large_graph_4096.dot 1024
```

---

## 📈 Performances attendues

Pour les grands graphes (1024+ sommets), la version parallèle devrait être plus rapide que la séquentielle :


---

## 🔍 Affichage des matrices

Les matrices sont affichées automatiquement si le graphe a **moins de 25 sommets** :
- Matrice d'adjacence
- Matrice D^(-1) initiale
- Blocs locaux distribués (version parallèle)
- Matrice de distances finale

Pour les graphes plus grands, seuls les benchmarks sont affichés.
