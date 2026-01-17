# Compilateur MPI
CXX = mpic++

# Options de compilation
CXXFLAGS = -std=c++11 -Wall -O2

# Bibliothèques à lier
LDFLAGS = -lcgraph

# Fichiers sources
SOURCES = PropLecteur.cpp ArnMPI.cpp ForGraph.cpp Utils.cpp FloydMPI.cpp PAM_MPI.cpp main_arn.cpp

# Fichiers objets
OBJECTS = $(SOURCES:.cpp=.o)

# Exécutable
EXECUTABLE = main_arn

# Règle par défaut
all: $(EXECUTABLE)

# Compilation de l'exécutable
$(EXECUTABLE): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

# Compilation des fichiers objets
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $<

# Nettoyage
clean:
	rm -f $(OBJECTS) $(EXECUTABLE)

# Recompilation complète
rebuild: clean all

# Exécution avec dataset 500 séquences (4 processus, blocs 25x25, 4 clusters)
run500: $(EXECUTABLE)
	mpirun -np 4 ./$(EXECUTABLE) dataset_500seq.fa 70 25 4

# Exécution avec dataset 2000 séquences (4 processus, blocs 50x50, 4 clusters)
run2000: $(EXECUTABLE)
	mpirun -np 4 ./$(EXECUTABLE) dataset_2000seq.fa 70 50 4

# Aide
help:
	@echo "Makefile pour le projet ARN (Classification de séquences ARN)"
	@echo ""
	@echo "Cibles disponibles :"
	@echo "  make all       - Compiler le programme"
	@echo "  make clean     - Supprimer les fichiers objets et l'exécutable"
	@echo "  make rebuild   - Recompiler complètement"
	@echo "  make run500    - Exécuter avec dataset_500seq.fa (4 proc, b=25, k=4)"
	@echo "  make run2000   - Exécuter avec dataset_2000seq.fa (4 proc, b=50, k=4)"
	@echo "  make help      - Afficher cette aide"
	@echo ""
	@echo "Exécution manuelle :"
	@echo "  mpirun -np X ./main_arn fichier.fa epsilon taille_bloc k_clusters"
	@echo ""
	@echo "Exemples :"
	@echo "  mpirun -np 4 ./main_arn dataset_500seq.fa 70 25 4"
	@echo "  mpirun --oversubscribe -np 16 ./main_arn dataset_2000seq.fa 70 500 4"

.PHONY: all clean rebuild run500 run2000 help
