CXX = mpic++
CXXFLAGS = -std=c++11 -O2 -Wall -fopenmp
LDFLAGS = -lcgraph

# Exécutable
TARGET = main_complet

# Fichiers sources
SOURCES = main_complet.cpp \
          NeedlemanWunsch.cpp \
          FloydMPI.cpp \
          PAM_MPI.cpp \
          ForGraph.cpp \
          PropLecteur.cpp \
          Utils.cpp

OBJECTS = $(SOURCES:.cpp=.o)

# Compilation par défaut
all: $(TARGET)

# Compilation du programme
$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJECTS) $(LDFLAGS)

# Compilation des fichiers objets
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Nettoyage
clean:
	rm -f $(OBJECTS) $(TARGET)

# Recompilation complète
rebuild: clean all

.PHONY: all clean rebuild
