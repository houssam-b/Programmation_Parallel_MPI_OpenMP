CC := g++
CFLAGS := -std=c++11 -Wall -Wextra -pedantic -O3
LDFLAGS := -lcgraph

MPICC := mpic++
MPIFLAGS := -std=c++11 -Wall -O3

.PHONY: all clean

# Par défaut : compiler la version MPI
all: main_mpi

# Version MPI
main_mpi: main_mpi.o ForGraph.o Utils.o FloydMPI.o
	$(MPICC) -o $@ $^ $(LDFLAGS)

main_mpi.o: main_mpi.cpp
	$(MPICC) $(MPIFLAGS) -c $< -o $@

FloydMPI.o: FloydMPI.cpp
	$(MPICC) $(MPIFLAGS) -c $< -o $@

# Version séquentielle
main: main.o ForGraph.o Utils.o
	$(CC) -o $@ $^ $(LDFLAGS)

main.o: main.cpp
	$(CC) $(CFLAGS) -c $< -o $@

ForGraph.o: ForGraph.cpp
	$(CC) $(CFLAGS) -c $< -o $@

Utils.o: Utils.cpp
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o main main_mpi *~