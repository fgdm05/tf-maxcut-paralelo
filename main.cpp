#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <vector>
#include <cmath>
#include <iostream>
#include <ctime>
#include <mpi.h>
#include <omp.h>
#include <climits>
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

const double MAX_TIME = 87.0;

class Grafo {
private:
    int n;
    int m;
    double peso_medio;
    vector<vector<Aresta>> adj;
    vector<int> melhor_sol;

public:
    Grafo(int n, int m) : n(n), m(m), adj(n) {}

    double getPesoMedio() {
        return peso_medio;
    }
    void setPesoMedio(double peso_medio) {
        this->peso_medio = peso_medio;
    }
    int getN() const {return n;}
    int getM() const {return m;}
    const vector<Aresta>& getVizinhos(int u) const {
        return adj[u];
    }

    void adicionarAresta(int u, int v, int w) {
        adj[u].push_back({v, w});
        adj[v].push_back({u, w});
    }

    vector<int> getMelhorSol() {
        return melhor_sol;
    }
    
    Result sam(double inicio, const int rank, uint seed, const int S, const double T0, const double T1) {
        int global_peso = INT_MIN;
        vector<int> global_solucao(n);
        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            uint thread_seed = seed + (rank + 1) * 2654435761u + (tid + 1) * 2246822519u;
            // #pragma omp critical 
            // {
            //     cout << "(rank, seed): " << rank << ' ' << thread_seed << endl;
            // }
            vector<int> solucao(n);
            vector<int> deltaNo(n, 0);
            int local_peso = INT_MIN;
            vector<int> local_solucao = solucao;

            while(omp_get_wtime() - inicio < MAX_TIME) {
                fill(deltaNo.begin(), deltaNo.end(), 0);
                int peso = 0;

                for (int i = 0; i < n; i++) {
                    solucao[i] = rand_r(&thread_seed) & 1;
                }
                            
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
                if(peso > local_peso) {
                    local_peso = peso;
                    local_solucao = solucao;
                }

                for(int s = 0; s < S; s++) {
                    
                    if((s & 63) == 0 && (omp_get_wtime() - inicio >= MAX_TIME)) {
                       break;
                    }
                    
                    double T = T0 * pow(T1/T0, (double)s / (S - 1));

                    for(int u = 0; u < n; u++) {
                        double r = (double) rand_r(&thread_seed) / RAND_MAX;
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
                            if(peso > local_peso) {
                                local_peso = peso;
                                local_solucao = solucao;
                            }
                        } 
                    }
                } 
            }
            #pragma omp critical
            {
                if (local_peso > global_peso) {
                    global_peso = local_peso;
                    global_solucao = local_solucao;
                }
            }
        }
        melhor_sol = global_solucao;
        Result ret = {global_peso, rank};
        return ret;
    }
};

Grafo lerArquivo(const char* path, const int rank) {
    int n = 0, m = 0;
    vector<int> u, v, w;
    if(rank == 0) {
        FILE* file = fopen(path, "r");
        if(file == NULL) {
            fprintf(stderr, "Erro ao abrir o arquivo %s", path);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        char linha[64];
        [[maybe_unused]] char* ret = fgets(linha, sizeof(linha), file);
        
        sscanf(linha, "%i %i\n", &n, &m);
        printf("%i %i\n", n, m);

        u.resize(m);
        v.resize(m);
        w.resize(m);

        for(int i = 0; fgets(linha, sizeof(linha), file); i++) {
            char* p = linha;
            u[i] = (int) strtol(p, &p, 10) - 1;
            v[i] = (int) strtol(p, &p, 10) - 1;
            w[i] = (int) strtol(p, &p, 10);
        }
        fclose(file);
    }

    int dimensoes[2] = {n, m};
    MPI_Bcast(dimensoes, 2, MPI_INT, 0, MPI_COMM_WORLD);
    n = dimensoes[0];
    m = dimensoes[1];

    if(rank != 0) {
        u.resize(m);
        v.resize(m);
        w.resize(m);
    }
   
    MPI_Bcast(u.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(v.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(w.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
    
    Grafo grafo(n, m);
    double peso_medio = 0.0;
    int i;
	for(i = 0; i < m; i++) {
        grafo.adicionarAresta(u[i], v[i], w[i]);
        peso_medio += abs(w[i]);
    }
    peso_medio /= m;
    grafo.setPesoMedio(peso_medio);

    return grafo;
}

int main(int argc, char* argv[]) {
    double inicio = omp_get_wtime();
    MPI_Init(&argc, &argv);
    
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if(argc < 2) {
        printf("main grafo.txt");
        MPI_Finalize();
        return 0;
    }

    const char* path = argv[1];
    Grafo grafo = lerArquivo(path, rank);

    const int S = 25000;
    const double T0 = max(1.0, grafo.getPesoMedio()*1.2); 
    const double T1 = .001;

    uint seed = (uint) time(NULL);
    Result solucao = grafo.sam(inicio, rank, seed, S, T0, T1);
    vector<Result> solucoes(size);

    MPI_Gather(
        &solucao, sizeof(Result), MPI_BYTE,
        solucoes.data(), sizeof(Result), MPI_BYTE,
        0, MPI_COMM_WORLD    
    );
    int rank_vencedor = 0;
    if(rank == 0) {
        printf("Rank 0 Mestre\n");
        Result melhor_global = solucoes[0];
        for (int i = 0; i < size; i++) {
            printf("Rank %i -> Custo: %i\n", solucoes[i].rank, solucoes[i].custo);

            if (solucoes[i].custo > melhor_global.custo) {
                melhor_global = solucoes[i];
            }
        }
        printf("\nMelhor global: Custo %i (Rank %i)\n",
            melhor_global.custo, melhor_global.rank);
        
        rank_vencedor = melhor_global.rank;  
    }

    MPI_Bcast(&rank_vencedor, 1, MPI_INT, 0, MPI_COMM_WORLD);

    vector<int> solucao_final;
    if(rank == 0) {
        solucao_final.resize(grafo.getN());
    }
    if(rank_vencedor == 0) {
        if(rank == 0) {
            solucao_final = grafo.getMelhorSol();
        } 
    } else {
        if(rank == rank_vencedor) {
            MPI_Send(grafo.getMelhorSol().data(), grafo.getN(), MPI_INT, 0, 0, MPI_COMM_WORLD);
        } else if(rank == 0) {
            MPI_Recv(solucao_final.data(), grafo.getN(), MPI_INT, rank_vencedor, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }
    if (rank == 0) {
        FILE* file = fopen("saida.txt", "w");
        
        for (int val : solucao_final) {
            fprintf(file, "%i", val);
        }
        fprintf(file, "\n");
        printf("Solucao gerada em saida.txt");
        
        fclose(file);
    }
    MPI_Finalize();    
    return 0;
}