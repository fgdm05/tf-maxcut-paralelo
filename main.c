#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define uint unsigned int
typedef struct aresta {
    int a, b;
    int w;
} Aresta;

uint seed;
int n, m;
Aresta* as;

void lerArquivo(const char* path) {
    FILE* file = fopen(path, "r");
    if(file == NULL) {
        fprintf(stderr, "Erro ao abrir o arquivo %s", path);
        exit(1);
    }

    int size_l = 50;
	char linha[size_l];
    char* ret = fgets(linha, size_l, file);
    
    sscanf(linha, "%i %i\n", &n, &m);
    printf("%i %i\n", n, m);
    
    as = (Aresta*) malloc(sizeof(Aresta)*n);
    int i;
	for(i = 0; fgets(linha, size_l, file); i++) {
		sscanf(linha, "%i %i %i\n", &as[i].a, &as[i].b, &as[i].w);
		printf("%i %i %i\n", as[i].a, as[i].b, as[i].w);
	}

	fclose(file);
}

int main(int argc, char* argv[]) {
    
    if(argc < 2) {
        printf("leitor grafo.txt");
        return 0;
    }

    const char* path = argv[1];
    seed = (uint) time(NULL);
    lerArquivo(path);
    

    
    return 0;
}