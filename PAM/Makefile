# Compilateur MPI
CXX = mpic++

# Options de compilation
CXXFLAGS = -std=c++11 -Wall -O2

# Bibliothèques à lier
LDFLAGS = -lcgraph

# Fichiers sources
SOURCES = ForGraph.cpp Utils.cpp FloydMPI.cpp PAM_MPI.cpp main_pam.cpp

# Fichiers objets
OBJECTS = $(SOURCES:.cpp=.o)

# Exécutable
EXECUTABLE = main_pam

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

# Exécution avec 4 processus
run: $(EXECUTABLE)
	mpirun -np 4 ./$(EXECUTABLE) Graphes/PetitExemple.dot 3

