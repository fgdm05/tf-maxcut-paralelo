#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <vector>
#include <cmath>
#include <algorithm>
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
    Grafo(int n, int m) : n(n), m(m), peso_medio(1.0), adj(n) {}

    double getPesoMedio() const {
        return peso_medio;
    }
    void setPesoMedio(double peso_medio) {
        this->peso_medio = peso_medio;
    }
    int getN() const { return n; }
    int getM() const { return m; }
    const vector<Aresta>& getVizinhos(int u) const {
        return adj[u];
    }

    void adicionarAresta(int u, int v, int w) {
        adj[u].push_back({v, w});
        adj[v].push_back({u, w});
    }

    const vector<int>& getMelhorSol() const {
        return melhor_sol;
    }

    // Cada thread roda uma cadeia de anelamento. A temperatura cai de T0 a T1
    // conforme o progresso do TEMPO (de t0 até inicio + MAX_TIME): a cadeia
    // sempre termina fria, usa todo o orçamento e nunca reaquece.
    Result sam(double inicio, const int rank, uint seed, const double T0, const double T1) {
        int global_peso = INT_MIN;
        vector<int> global_solucao(n);

        const double t0 = omp_get_wtime();
        const double prazo = inicio + MAX_TIME;
        const double duracao = max(prazo - t0, 1e-3);

        // Para grafos pequenos, checa o relogio a cada 8 varreduras;
        // para grafos grandes, checa a cada varredura.
        const long long mascara_tempo = (n > 20000) ? 0 : 7;

        #pragma omp parallel
        {
            int tid = omp_get_thread_num();
            uint thread_seed = seed + (rank + 1) * 2654435761u + (tid + 1) * 2246822519u;

            #pragma omp critical 
            {
                printf("(rank, tid, seed) : (%d, %d, %u)\n", rank, tid, thread_seed);
            }
            vector<int> solucao(n);
            vector<int> deltaNo(n, 0);
            int peso = 0;

            for (int i = 0; i < n; i++) {
                solucao[i] = rand_r(&thread_seed) & 1;
            }

            for (int u = 0; u < n; u++) {
                for (const auto& ar : getVizinhos(u)) {
                    int vizinho = ar.v;
                    if (solucao[vizinho] != solucao[u]) {
                        peso += ar.w;
                        deltaNo[u] -= ar.w;
                    } else {
                        deltaNo[u] += ar.w;
                    }
                }
            }
            peso /= 2;

            int local_peso = peso;
            vector<int> local_solucao = solucao;

            double T = T0;
            const double razao_T = T1 / T0;
            const double diff_T = T0 - T1;
            
            for (long long s = 0; true; s++) {
                if ((s & mascara_tempo) == 0) {
                    double progresso = (omp_get_wtime() - t0) / duracao;
                    if (progresso >= 1.0) break;
                    if (m <= 100000)
                        T = T0 * pow(razao_T, progresso);
                    else
                        T = T0 - diff_T * progresso;
                        // queda mais lenta (linear)
                }

                for (int u = 0; u < n; u++) {
                    int d = deltaNo[u];
                    bool aceita = (d >= 0);

                    if (!aceita && d > -12.0 * T) {
                        double r = (double) rand_r(&thread_seed) / RAND_MAX;
                        aceita = (r <= exp(d / T));
                    }

                    if (aceita) {
                        peso += d;
                        solucao[u] ^= 1;
                        deltaNo[u] = -d;

                        for (const auto& ar : getVizinhos(u)) {
                            int v = ar.v;
                            int w = ar.w;

                            if (solucao[v] != solucao[u]) {
                                deltaNo[v] -= 2 * w;
                            } else {
                                deltaNo[v] += 2 * w;
                            }
                        }

                        if (peso > local_peso) {
                            local_peso = peso;
                            local_solucao = solucao;
                        }
                    }
                }
            }

            #pragma omp critical
            {
                printf("Rank %d | Thread %d -> Custo: %d\n", rank, tid, local_peso);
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

    if (rank == 0) {
        FILE* file = fopen(path, "r");
        if (file == NULL) {
            fprintf(stderr, "Erro ao abrir o arquivo %s\n", path);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        char linha[256];
        if (fgets(linha, sizeof(linha), file) == NULL ||
            sscanf(linha, "%i %i", &n, &m) != 2 || n < 1 || m < 0) {
            fprintf(stderr, "Cabecalho do grafo invalido\n");
            fclose(file);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        printf("%i %i\n", n, m);

        u.resize(m);
        v.resize(m);
        w.resize(m);

        int lidas = 0;
        while (lidas < m && fgets(linha, sizeof(linha), file)) {
            char *p = linha, *fim;
            long a = strtol(p, &fim, 10); if (fim == p) continue; p = fim;
            long b = strtol(p, &fim, 10); if (fim == p) continue; p = fim;
            long c = strtol(p, &fim, 10);
            if (fim == p) c = 1; // Peso padrao 1 caso a coluna de peso nao exista

            if (a < 1 || a > n || b < 1 || b > n || a == b) continue;

            u[lidas] = (int) a - 1;
            v[lidas] = (int) b - 1;
            w[lidas] = (int) c;
            lidas++;
        }
        fclose(file);

        if (lidas < m) {
            fprintf(stderr, "Aviso: %i arestas validas de %i declaradas\n", lidas, m);
            m = lidas;
            u.resize(m);
            v.resize(m);
            w.resize(m);
        }
    }

    int dimensoes[2] = {n, m};
    MPI_Bcast(dimensoes, 2, MPI_INT, 0, MPI_COMM_WORLD);
    n = dimensoes[0];
    m = dimensoes[1];

    if (rank != 0) {
        u.resize(m);
        v.resize(m);
        w.resize(m);
    }

    if (m > 0) {
        MPI_Bcast(u.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(v.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(w.data(), m, MPI_INT, 0, MPI_COMM_WORLD);
    }

    Grafo grafo(n, m);
    double soma_pesos = 0.0;
    for (int i = 0; i < m; i++) {
        grafo.adicionarAresta(u[i], v[i], w[i]);
        soma_pesos += abs(w[i]);
    }
    grafo.setPesoMedio((m > 0) ? (soma_pesos / m) : 1.0);

    return grafo;
}

int main(int argc, char* argv[]) {
    double inicio = omp_get_wtime();
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    if (argc < 2) {
        if (rank == 0) printf("uso: main grafo.txt [saida.txt] [T0] [T1] [seed]\n");
        MPI_Finalize();
        return 0;
    }

    const char* path = argv[1];
    const char* saida = argc > 2 ? argv[2] : "saida.txt";

    Grafo grafo = lerArquivo(path, rank);

    const double T0 = argc > 3 ? atof(argv[3]) : max(1.0, grafo.getPesoMedio() * 1.2);
    const double T1 = argc > 4 ? atof(argv[4]) : 0.03;
    uint seed = 0;
    if(rank == 0) {
        seed = (argc > 5) ? (uint) strtoul(argv[5], NULL, 10) : (uint) time(NULL);
    }
    MPI_Bcast(&seed, 1, MPI_UNSIGNED, 0, MPI_COMM_WORLD);
    
    Result solucao = grafo.sam(inicio, rank, seed, T0, T1);
    vector<Result> solucoes(size);

    MPI_Gather(
        &solucao, sizeof(Result), MPI_BYTE,
        solucoes.data(), sizeof(Result), MPI_BYTE,
        0, MPI_COMM_WORLD
    );

    int rank_vencedor = 0;
    if (rank == 0) {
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
    if (rank == 0) {
        solucao_final.resize(grafo.getN());
    }

    if (rank_vencedor == 0) {
        if (rank == 0) {
            solucao_final = grafo.getMelhorSol();
        }
    } else {
        if (rank == rank_vencedor) {
            MPI_Send(grafo.getMelhorSol().data(), grafo.getN(), MPI_INT, 0, 0, MPI_COMM_WORLD);
        } else if (rank == 0) {
            MPI_Recv(solucao_final.data(), grafo.getN(), MPI_INT, rank_vencedor, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        }
    }

    if (rank == 0) {
        FILE* file = fopen(saida, "w");
        if (file == NULL) {
            fprintf(stderr, "Erro ao criar o arquivo %s\n", saida);
        } else {
            for (int val : solucao_final) {
                fprintf(file, "%i", val);
            }
            fprintf(file, "\n");
            fclose(file);
            printf("Solucao gerada em %s\n", saida);
        }
    }

    MPI_Finalize();
    return 0;
}