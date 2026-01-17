# Floyd + PAM Parallèle avec MPI

## 🛠️ Compilation

### Compilation simple

```bash
make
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

### Syntaxe générale

```bash
mpirun -np <nombre_processus> ./main_pam <fichier.dot> <taille_bloc> <k_clusters>
```

### Option importante

Si votre machine n'a pas assez de cœurs physiques, utilisez `--oversubscribe` :

```bash
mpirun --oversubscribe -np 16 ./main_pam Graphes/Exemple2.dot 5 3
```

---

## 📊 Paramètres et contraintes

### 1. Nombre de processus (nprocs)

**Contrainte :** Doit être un **carré parfait**

```
nprocs ∈ {1, 4, 9, 16, 25, 36, 49, 64, 81, 100, 121, 144, ...}
```

**Raison :** Le programme utilise une grille 2D de processus pour Floyd : `grille = sqrt(nprocs)`

### 2. Taille de bloc (b)

**Contrainte :** `n = grille × b`

**IMPORTANT :** Le nombre de sommets `n` **doit être divisible** par `√nprocs`

**Formule de calcul :**
```
b = n / √nprocs
```

**Exemple :**
- Pour n=1024 sommets et 4 processus : `b = 1024 / √4 = 512` ✓
- Pour n=20 sommets et 4 processus : `b = 20 / √4 = 10` ✓
- Pour n=8 sommets et 9 processus : `b = 8 / √9 = 8 / 3 ≈ 2.67` ✗ (invalide!)

**Si n n'est pas divisible par √nprocs, le programme causera une erreur de segmentation.**

### 3. Nombre de clusters (k)

**Contrainte :** `1 ≤ k ≤ n`

**Recommandation :** Choisir k beaucoup plus petit que n pour des résultats pertinents.

---

## 📝 Exemples d'exécution

### Graphe PetitExemple.dot (8 sommets)

```bash
# 4 processus (grille 2×2, bloc 4×4, 3 clusters)
mpirun -np 4 ./main_pam Graphes/PetitExemple.dot 4 3

# 9 processus - Impossible (8 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 2×2, 4 clusters)
mpirun --oversubscribe -np 16 ./main_pam Graphes/PetitExemple.dot 2 4
```

---

### Graphe Exemple2.dot (20 sommets)

```bash
# 4 processus (grille 2×2, bloc 10×10, 3 clusters)
mpirun -np 4 ./main_pam Graphes/Exemple2.dot 10 3

# 9 processus - Impossible (20 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 5×5, 5 clusters)
mpirun --oversubscribe -np 16 ./main_pam Graphes/Exemple2.dot 5 5
```

---

### Graphe large_graph_1024.dot (1024 sommets)

```bash
# 4 processus (grille 2×2, bloc 512×512, 10 clusters)
mpirun -np 4 ./main_pam Graphes/large_graph_1024.dot 512 3

# 9 processus - Impossible (1024 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 256×256, 20 clusters)
mpirun --oversubscribe -np 16 ./main_pam Graphes/large_graph_1024.dot 256 3
```

---

### Graphe large_graph_4096.dot (4096 sommets)

```bash
# 4 processus (grille 2×2, bloc 2048×2048, 20 clusters)
mpirun -np 4 ./main_pam Graphes/large_graph_4096.dot 2048 5

# 9 processus - Impossible (4096 n'est pas divisible par 3)

# 16 processus (grille 4×4, bloc 1024×1024, 40 clusters)
mpirun --oversubscribe -np 16 ./main_pam Graphes/large_graph_4096.dot 1024 5
```

---

## 📈 Déroulement du programme

Le programme exécute deux algorithmes en séquence :

1. **Floyd-Warshall parallèle** : Calcule la matrice de distances entre tous les sommets
2. **PAM parallèle** : Effectue le clustering en k groupes basé sur les distances

### Sorties du programme

- **Matrice d'adjacence** (si n < 25)
- **Matrice D^(-1) initiale** (si n < 25)
- **Blocs locaux distribués** (si n < 25)
- **Matrice de distances finale** (si n < 25)
- **BENCHMARK: Floyd** - Temps d'exécution de Floyd
- **Médoïdes initiaux** - Points de départ du clustering
- **Itérations PAM** - Progression de l'algorithme
- **Médoïdes finaux** - Centres des k clusters
- **BENCHMARK: PAM** - Temps d'exécution de PAM
- **BENCHMARK: Total** - Temps total d'exécution

---

## 🔍 Affichage des matrices

Les matrices sont affichées automatiquement si le graphe a **moins de 25 sommets** :
- Matrice d'adjacence
- Matrice D^(-1) initiale
- Blocs locaux distribués
- Matrice de distances finale après Floyd

Pour les graphes plus grands, seuls les benchmarks et résultats du clustering sont affichés.

---

## 💡 Conseils d'utilisation

- Pour de meilleurs résultats PAM, choisir `k` adapté à la structure du graphe
- Les petits graphes affichent toutes les matrices pour faciliter le débogage
- Les grands graphes optimisent l'affichage pour les performances
- Utilisez `--oversubscribe` si vous n'avez pas assez de cœurs physiques
