
## Compilation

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
mpirun [OPTIONS_MPI] -np <nombre_processus> ./main_arn <fichier.fa> <epsilon> <taille_bloc> <k_clusters>
```

### Option importante

Si votre machine n'a pas assez de cœurs physiques, utilisez `--oversubscribe` :

```bash
mpirun --oversubscribe -np 16 ./main_arn dataset_2000seq.fa 70 500 4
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

**Contrainte :** `n = grille × b` où n est le nombre de séquences

**IMPORTANT :** Le nombre de séquences `n` **doit être divisible** par `√nprocs`

**Formule de calcul :**
```
b = n / √nprocs
```

**Exemple :**
- Pour n=500 séquences et 4 processus : `b = 500 / √4 = 500 / 2 = 250` ✓
- Pour n=2000 séquences et 4 processus : `b = 2000 / √4 = 2000 / 2 = 1000` ✓
- Pour n=500 séquences et 9 processus : `b = 500 / √9 = 500 / 3 ≈ 166.67` ✗ (invalide!)

**Si n n'est pas divisible par √nprocs, le programme causera une erreur de segmentation.**

### 3. Epsilon

Seuil de distance de Hamming pour créer une arête dans le graphe.
Si `distance(seq_i, seq_j) < epsilon`, une arête est créée.

**Valeur recommandée :** 70

### 4. k_clusters

Nombre de clusters pour l'algorithme PAM.

**Valeur recommandée :** 4

---

## 📝 Exemples d'exécution

### Avec dataset_500seq.fa (500 séquences)

#### 4 processus
```bash
mpirun -np 4 ./main_arn dataset_500seq.fa 70 250 4
```
- Grille : 2×2
- Taille bloc : 25
- 4 clusters

#### 16 processus
```bash
mpirun --oversubscribe -np 16 ./main_arn dataset_500seq.fa 70 125 4
```

#### Avec make
```bash
make run500
```

### Avec dataset_2000seq.fa (2000 séquences)

#### 4 processus
```bash
mpirun -np 4 ./main_arn dataset_2000seq.fa 70 50 4
```
- Grille : 2×2
- Taille bloc : 50
- 4 clusters

#### 16 processus
```bash
mpirun --oversubscribe -np 16 ./main_arn dataset_2000seq.fa 70 500 4
```
- Grille : 4×4
- Taille bloc : 500
- 4 clusters

#### Avec make
```bash
make run2000
```

---

## 📌 Pipeline d'exécution

Le programme exécute les étapes suivantes :

1. **Lecture des séquences ARN** (fichier FASTA)
2. **Calcul de la matrice de Hamming** (parallèle)
   - Distance entre chaque paire de séquences
   - Application du seuil epsilon
3. **Algorithme de Floyd-Warshall** (parallèle)
   - Calcul des plus courts chemins
4. **Algorithme PAM** (parallèle)
   - Classification en k clusters
