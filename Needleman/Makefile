CXX = g++
CXXFLAGS = -std=c++11 -O2 -Wall -fopenmp

# Exécutable principal
TARGET = main

# Fichiers sources
SOURCES = main.cpp NeedlemanWunsch.cpp PropLecteur.cpp
OBJECTS = $(SOURCES:.cpp=.o)

# Compilation par défaut
all: $(TARGET)

# Compilation de l'exécutable principal
$(TARGET): $(OBJECTS)
	$(CXX) $(CXXFLAGS) -o $(TARGET) $(OBJECTS)

# Compilation des fichiers objets
%.o: %.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Nettoyage
clean:
	rm -f $(OBJECTS) $(TARGET)

# Recompilation complète
rebuild: clean all

.PHONY: all clean rebuild
