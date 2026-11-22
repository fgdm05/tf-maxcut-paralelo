CC = mpic++
CFLAGS = -O3 -Wall -Wextra -march=native

all: gerador verificador main

gerador: gerador.c
	gcc $(CFLAGS) -o $@ $<

verificador: verificador.c
	gcc $(CFLAGS) -o $@ $<

main: main.cpp
	$(CC) $(CFLAGS) -fopenmp -o $@ $<

run:
	mpirun --map-by ppr:1:node -hostfile hosts.txt ./main grafo.txt

# Recria as instâncias geradas de entradas/ (exemplo_n5.txt é escrito à mão).
entradas: gerador
	set -e; for n in 20 100 1000 20000 100000; do ./gerador $$n 1 > entradas/n$${n}_s1.txt; done

clean:
	rm -f gerador verificador main

.PHONY: all entradas clean
