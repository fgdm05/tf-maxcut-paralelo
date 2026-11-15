#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <vector>
#include <cmath>
#include <iostream>
#include <mpi.h>
#define uint unsigned int
using namespace std;

typedef struct aresta {
    int v;
    int w;
} Aresta;

typedef struct result {
    int custo;
    int rank;
} Result;

class Grafo {
private:
    int n;
    int m;
    
    vector<vector<Aresta>> adj;


public:
    Grafo(int n, int m) : n(n), m(m), adj(n) {}

    int getN() const {return n;}
    int getM() const {return m;}
    const vector<Aresta>& getVizinhos(int u) const {
        return adj[u];
    }

    void adicionarAresta(int u, int v, int w) {
        adj[u].push_back({v, w});
        adj[v].push_back({u, w});
    }
    
    Result sam(int rank, uint seed, int S, double T0, double T1) {
        cout << "(rank, seed): " <<  rank << ' ' << seed << endl;
        vector<int> solucao(n);
        int i;
        for(i = 0; i < n; i++) {
            solucao[i] = rand_r(&seed) & 1;
        }

        vector<int> deltaNo(n, 0);
        int peso = 0;

        for(int u = 0; u < n; u++) {
            for(const auto& ar: getVizinhos(u)) {
                int vizinho = ar.v;
                if(solucao[vizinho] != solucao[u]) {
                    peso += ar.w;
                    deltaNo[u] -= ar.w;
                } else {
                    deltaNo[u] += ar.w;
                }
            }
        }
        peso /= 2;

        int melhor_peso = peso;
        vector<int> melhor_solucao = solucao;

        for(int s = 0; s < S; s++) {
            double T = T0 * pow(T1/T0, (double)s / (S - 1));
            for(int u = 0; u < n; u++) {
                double r = (double) rand_r(&seed) / RAND_MAX;
                if(deltaNo[u] >= 0 || r <= exp(deltaNo[u]/T)) {
                    peso += deltaNo[u];
                    solucao[u] ^= 1;
                    deltaNo[u] = -deltaNo[u];

                    for(const auto& ar : getVizinhos(u)) {
                        int v = ar.v;
                        int w = ar.w;

                        if(solucao[v] != solucao[u]) {
                            deltaNo[v] -= 2*w;
                        } else {
                            deltaNo[v] += 2*w;
                        }
                    }
                    if(peso > melhor_peso) {
                        melhor_peso = peso;
                        melhor_solucao = solucao;
                    }
                } 
            }
        }
    
        // salvar melhorSolucao, mas pegar depois de definir quem teve melhor_peso (comunicar depois)
        Result ret = {melhor_peso, rank};
        return ret;
    }
};



Grafo lerArquivo(const char* path) {
    FILE* file = fopen(path, "r");
    if(file == NULL) {
        fprintf(stderr, "Erro ao abrir o arquivo %s", path);
        exit(1);
    }

    int size_l = 50;
	char linha[size_l];
    [[maybe_unused]] char* ret = fgets(linha, size_l, file);
    
    int n, m;
    sscanf(linha, "%i %i\n", &n, &m);
    printf("%i %i\n", n, m);
    
    Grafo grafo(n, m);

    int i;
	for(i = 0; fgets(linha, size_l, file); i++) {
        int u, v, w;
        sscanf(linha, "%i %i %i\n", &u, &v, &w);
		
		grafo.adicionarAresta(u-1,v-1,w);
        // printf("%i %i %i\n", u, v, w);
	}

	fclose(file);
    return grafo;
}

int main(int argc, char* argv[]) {
    MPI_Init(&argc, &argv);

    int rank, size;
    
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if(argc < 2) {
        printf("main grafo.txt");
        return 0;
    }

    const char* path = argv[1];
    // seed = (uint) time(NULL);
    Grafo grafo = lerArquivo(path);

    int S = 1000;
    double T0 = 10.0, T1 = .001;

    uint seed = (uint) time(NULL) + rank;
    Result solucao = grafo.sam(rank, seed, S, T0, T1);
    
    vector<Result> solucoes(size);

    MPI_Gather(
            &solucao, sizeof(Result), MPI_BYTE,
            solucoes.data(), sizeof(Result), MPI_BYTE,
            0, MPI_COMM_WORLD    
    );

    if(rank == 0) {
        printf("Rank 0 Mestre\n");
        Result melhor_global = solucoes[0];
        for (int i = 1; i < size; i++) {
            printf("Rank %i -> Custo: %i\n", solucoes[i].rank, solucoes[i].custo);
            // cout << "Rank " << solucoes[i].rank 
            //           << " -> Custo: " << solucoes[i].custo << "\n";
            
            if (solucoes[i].custo > melhor_global.custo) {
                melhor_global = solucoes[i];
            }
        }
        cout << "\nMelhor global: Custo " << melhor_global.custo 
                  << " (Rank " << melhor_global.rank << ")\n";
    
        
    }

    
    MPI_Finalize();

    // for(int i = 0; i < solucao.size(); i++) {
    //     printf("%d ", solucao[i]);
    // }

    
    return 0;
}