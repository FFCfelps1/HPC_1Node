# Exercício 1 – Sections + Tasks

**Resposta curta:** as tasks dão resultados corretos e são mais rápidas que a boucle `i` entre 16 e 32 threads, com 1 a 16 linhas por task. O melhor resultado é cerca de **50 Gflops**, com 4 linhas por task e 31 ou 32 threads (S ≈ 18).

Condições: nó `kyle51`, 30/11/2026, matrizes 4096 × 4096, `gcc -O3 -funroll-loops`, 2 execuções por teste. Dados brutos: [resultados_tasks.txt](HPC1N-TP1/resultados_tasks.txt).

---

## Parte A – Entender o exercício

### A.1 O problema

Calculamos C = A × B, com matrizes de 4096 × 4096. Cada linha de C pode ser calculada sem conhecer as outras. São 4096 trabalhos independentes, e a pergunta é: **como distribuí-los entre os threads?**

- **TP1 (boucle `i`, `parallel for`):** as linhas são divididas **antes** de começar, em partes iguais. Com 4 threads, cada um recebe 1024 linhas fixas.
- **Este exercício (tasks):** as linhas são cortadas em pacotes, e cada thread pega um novo pacote **quando fica livre**.

### A.2 Uma analogia

Uma cozinha precisa preparar 4096 pratos.

| Na cozinha | No programa |
|---|---|
| Cozinheiro | Thread |
| Posto de trabalho | Núcleo do processador |
| Prato | Linha de C |
| Comanda com alguns pratos | Task |
| Pratos por comanda | `LPT` (linhas por task) |
| Chefe que escreve as comandas de 1/4 dos pratos | Section |
| Ninguém vai embora antes de tudo estar pronto | Barreira |

- **`parallel for`:** cada cozinheiro recebe no início uma lista fixa. Quem é lento atrasa todos, porque os outros terminam e esperam.
- **Tasks:** as comandas ficam em um balcão. Quem termina pega a próxima, então um cozinheiro lento simplesmente faz menos comandas.

### A.3 Vocabulário

| Termo | O que é |
|---|---|
| **Thread** | Uma sequência de execução do programa. Vários threads trabalham ao mesmo tempo. |
| **Núcleo físico / lógico** | O Kyle tem 16 núcleos físicos, e cada um aparece como 2 lógicos (hyperthreading): 32 no total. Dois threads no mesmo núcleo físico dividem as unidades de cálculo. |
| **`parallel`** | Cria os threads, uma única vez. |
| **`sections` / `section`** | Blocos de código diferentes. Cada `section` é executada por um só thread. |
| **`task`** | Um trabalho guardado para ser feito por qualquer thread livre. |
| **Barreira** | Ponto em que todos esperam. A do fim do `sections` só termina quando todas as tasks acabaram. |
| **`firstprivate`** | Cada task guarda sua própria cópia dos limites `l` e `end`. |
| **`LPT`** | Linhas de C calculadas por task. Muda com a variável de ambiente `LPT`. |
| **Grão** | Quantidade de cálculo em cada task. LPT pequeno = grão fino. |
| **Gflops** | Bilhões de operações por segundo. Maior é melhor. |
| **Speedup S** | Desempenho com n threads ÷ desempenho com 1 thread. |
| **Eficiência** | S ÷ n. 100 % seria perfeito. |

### A.4 O código, passo a passo

```c
#pragma omp parallel            // 1. cria os threads
{
  #pragma omp sections          // 2. distribui 4 blocos
  {
    #pragma omp section
    CreateTasks(0, linesPerTask);   // linhas    0 a 1023
    #pragma omp section
    CreateTasks(1, linesPerTask);   // linhas 1024 a 2047
    #pragma omp section
    CreateTasks(2, linesPerTask);   // linhas 2048 a 3071
    #pragma omp section
    CreateTasks(3, linesPerTask);   // linhas 3072 a 4095
  }                             // 5. barreira: espera todas as tasks
}
```

Dentro de `CreateTasks`:

```c
for (int l = first; l < last; l += linesPerTask) {          // 3. corta em pacotes
  int end = (l + linesPerTask < last) ? l + linesPerTask : last;
  #pragma omp task firstprivate(l, end)                     // 4. uma task por pacote
  for (int i = l; i < end; i++)
    for (int k = 0; k < SIZE; k++)
      for (int j = 0; j < SIZE; j++)
        C[i][j] += A[i][k] * B[k][j];                       // o mesmo ikj do kernel 3
}
```

Cada linha de C pertence a uma só task. Por isso não há conflito de escrita e não é preciso `reduction` nem `critical`.

### A.5 O que é LPT, com números

| LPT | Tasks no total | Duração calculada de uma task |
|---:|---:|---:|
| 1 | 4096 | 12 ms |
| 4 | 1024 | 49 ms |
| 16 | 256 | 195 ms |
| 64 | 64 | 0,78 s |
| 256 | 16 | 3,1 s |

Uma linha custa 2 × 4096 × 4096 ≈ 33,6 milhões de operações. As durações são essas operações divididas por 2,76 Gflops (1 thread).

O compromisso, em teoria:

- **LPT pequeno:** boa distribuição do trabalho, mas mais tasks para gerenciar.
- **LPT grande:** pouca gestão, mas poucas tasks. Com LPT = 256 são 16 tasks, então **no máximo 16 threads trabalham**.

---

## Parte B – Resultados

### B.1 O resultado está correto

Referência: kernel 3 com 1 thread. Os 3 valores mostrados pelo programa foram iguais nas 9 combinações testadas (LPT = 1, 7, 16 com 1, 4, 5 threads).

| Elemento | Valor |
|---|---:|
| `C[0][4095]` | 93824978255872 |
| `C[2048][2048]` | 288324178237456384 |
| `C[4095][0]` | 576273113772195840 |

- **LPT = 7** não divide 1024: testa se as linhas que sobram são calculadas.
- **5 threads** é mais do que as 4 sections: pelo menos um thread só executa tasks.
- Três elementos não provam tudo. Em um PC, a matriz inteira foi comparada com a do kernel 3 (tamanho 1027, LPT = 7) e era idêntica.

### B.2 Desempenho (Gflops, média de 2 execuções)

O melhor valor de cada linha está em negrito. As médias próximas não são necessariamente diferentes: veja B.4.

| Threads | boucle `i` | LPT = 1 | LPT = 4 | LPT = 16 | LPT = 64 | LPT = 256 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2,76 | 2,78 | 2,74 | **2,83** | 2,70 | 2,79 |
| 2 | 5,25 | 5,46 | **5,80** | 5,55 | 5,77 | 5,71 |
| 4 | 9,52 | **9,65** | 9,64 | 9,64 | 9,58 | 9,41 |
| 8 | 16,35 | 16,93 | **17,60** | 17,49 | 16,88 | 16,34 |
| 16 | 24,70 | **26,95** | 26,91 | 26,40 | 25,17 | 24,73 |
| 24 | 30,98 | 41,50 | **41,52** | 39,47 | 35,12 | 24,98 |
| 31 | 42,84 | 48,73 | **49,68** | 48,77 | 42,04 | 24,70 |
| 32 | 40,18 | 46,74 | **50,07** | 45,21 | 41,33 | 24,66 |
| 64 | 20,97 | 20,00 | 20,48 | 22,26 | 21,32 | **26,20** |

### B.3 Mínimo e máximo

| Threads | boucle `i` | LPT = 1 | LPT = 4 | LPT = 16 | LPT = 64 | LPT = 256 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2,70–2,81 | 2,70–2,86 | 2,72–2,77 | 2,80–2,85 | 2,69–2,71 | 2,72–2,86 |
| 2 | 5,04–5,45 | 5,23–5,68 | 5,76–5,84 | 5,52–5,58 | 5,76–5,78 | 5,63–5,79 |
| 4 | 9,38–9,66 | 9,52–9,78 | 9,56–9,71 | 9,62–9,66 | 9,54–9,62 | 9,41–9,42 |
| 8 | 16,18–16,53 | 16,88–16,99 | 17,51–17,69 | 17,44–17,55 | 16,49–17,28 | 16,20–16,49 |
| 16 | 24,62–24,77 | 26,93–26,97 | 26,82–27,00 | 26,38–26,42 | 25,11–25,22 | 24,10–25,36 |
| 24 | 30,76–31,21 | 39,72–43,28 | 40,07–42,97 | 38,61–40,33 | 34,81–35,44 | 24,51–25,44 |
| 31 | 41,75–43,92 | 48,47–48,98 | 49,26–50,11 | 47,96–49,57 | 39,58–44,50 | 24,63–24,76 |
| 32 | 38,58–41,78 | 45,55–47,92 | 49,88–50,25 | 43,25–47,17 | 38,51–44,15 | 24,50–24,83 |
| 64 | 19,62–22,32 | 19,48–20,52 | 19,93–21,04 | 20,70–23,81 | 21,24–21,41 | 25,93–26,47 |

### B.4 Speedup e ganho das tasks

Speedup em relação à boucle `i` com 1 thread (2,76 Gflops). Ganho = média de LPT = 4 comparada à da boucle `i` com o mesmo número de threads.

| Threads | S boucle `i` | S tasks (LPT = 4) | Eficiência tasks | Ganho das tasks |
|---:|---:|---:|---:|---:|
| 1 | 1,00 | 0,99 | 99 % | −0,6 % |
| 2 | 1,90 | 2,10 | 105 % | +10,5 % (*) |
| 4 | 3,45 | 3,49 | 87 % | +1,2 % |
| 8 | 5,93 | 6,38 | 80 % | +7,6 % |
| 16 | 8,95 | 9,76 | 61 % | +9,0 % |
| 24 | 11,23 | 15,05 | 63 % | **+34,0 %** |
| 31 | 15,53 | 18,01 | 58 % | **+16,0 %** |
| 32 | 14,57 | 18,15 | 57 % | **+24,6 %** |
| 64 | 7,60 | 7,43 | 12 % | −2,3 % |

(*) Não confiável: com 2 threads, a boucle `i` foi medida antes de uma interrupção do script e as tasks depois. As medidas de 4 threads em diante são todas posteriores à retomada. As de 1 thread são todas anteriores, inclusive a referência do speedup.

Duas execuções do mesmo teste diferem em até 15 % (32 threads com LPT = 64 e 64 threads com LPT = 16). Só considero real um ganho em que **a pior execução das tasks ainda supera a melhor da boucle `i`**. Com LPT = 4 isso vale para 8, 16, 24, 31 e 32 threads (e para 2 threads, mas aí a comparação não é confiável, como explicado acima). Com duas execuções, continua sendo um indício, não uma prova estatística.

---

## Parte C – Análise

### C.1 As tasks custam caro?

Não de forma mensurável. Com 1 thread, as médias vão de 2,70 a 2,83 Gflops, 4,7 % entre a menor e a maior, e duas execuções do mesmo teste já diferem em até 5,9 %. Mesmo com LPT = 1, cada task dura cerca de 12 ms, e criar uma task costuma levar microssegundos ou menos (valor usual, não medido aqui).

### C.2 Por que as tasks ganham da boucle `i`?

O ganho é pequeno até 8 threads, 9 % com 16 e o maior com **24 threads (+34 %)**. A explicação mais provável é o equilíbrio de carga:

- Com 24 threads em 16 núcleos físicos, se os threads se espalharem, 8 núcleos têm 2 threads e 8 têm só 1. Os que dividem um núcleo são mais lentos.
- **Boucle `i`:** todos recebem o mesmo número de linhas. Os rápidos terminam e esperam os lentos na barreira.
- **Tasks:** os rápidos pegam mais tasks, e todos trabalham até o fim.

Com 16 threads, a diferença de velocidade pode vir de outras causas (threads que dividem um núcleo, acesso à memória do outro processador, sistema operacional). Não medimos a posição dos threads nem o tempo de cada um, então isso continua uma hipótese.

### C.3 Qual LPT escolher?

- **LPT = 1, 4 ou 16:** os melhores. LPT = 4 tem a melhor média com 31 e 32 threads, mas com 16, 24 e 31 ele é praticamente igual a LPT = 1.
- **LPT = 64:** perde a partir de 16 threads. São só 64 tasks: com 24 threads são 3 lotes (24 + 24 + 16), e o último não ocupa todos os threads.
- **LPT = 256:** fica em cerca de 25 Gflops de 16 a 32 threads, porque só existem 16 tasks. Os outros threads não têm o que fazer.

### C.4 A previsão estava certa?

Antes de medir, calculamos a eficiência máxima permitida pelo número de tasks, (T / n) / ⌈T / n⌉, supondo tasks de mesma duração. Para comparar, usamos o desempenho de cada LPT dividido pelo de LPT = 1:

| Caso | Previsto | Medido | Conclusão |
|---|---:|---:|---|
| 24 threads, LPT = 16 | 97 % | 95 % | Compatível |
| 24 threads, LPT = 64 | 89 % | 85 % | Compatível |
| 24 threads, LPT = 256 | 67 % | 60 % | Um pouco pior |
| 31 threads, LPT = 64 | 69 % | 86 % | **Previsão pessimista** |
| 31 threads, LPT = 256 | 52 % | 51 % | Compatível |
| 32 threads, LPT = 256 | 50 % | 53 % | Compatível |

A previsão de 31 threads com LPT = 64 errou. Ela supõe tasks de mesma duração, o que não é verdade: threads que dividem um núcleo são mais lentos, e quando muitos param, os que restam têm mais memória e mais unidades de cálculo disponíveis. Esse caso também é o mais instável (12 % entre as duas execuções).

Também prevíamos um empate até 16 threads, e as tasks ganharam 9 % com 16. E esperávamos uma ajuda acima de 32 threads, que não apareceu com 64.

### C.5 O que acontece com 64 threads?

O desempenho cai para cerca de 20 a 22 Gflops, com as tasks ou com a boucle `i`. Há 64 threads para 32 núcleos lógicos, que se alternam. As tasks não resolvem isso.

A exceção é LPT = 256, com 26,2 Gflops: só há 16 tasks, então só 16 threads calculam ao mesmo tempo, e o valor é próximo do de 16 threads (24,7).

### C.6 Quantos threads usar?

- **Tasks:** 31 ou 32 (49,7 e 50,1 Gflops com LPT = 4, praticamente iguais).
- **Boucle `i`:** 31 threads (42,8) contra 32 (40,2). A diferença de 6,6 % é pequena diante das variações de 5 a 8 % entre execuções.

A eficiência cai de cerca de 87 % com 4 threads para 57 % com 32. Um limite provável é a memória: as tasks mudam a distribuição do trabalho, mas cada linha de C continua exigindo a leitura de toda a matriz B (128 Mo).

---

## Parte D – Limites das medidas

1. Só 2 execuções por teste, com diferenças de até 15 %.
2. A posição dos threads nos núcleos não foi fixada nem registrada.
3. A referência de 1 thread e a boucle `i` com 2 threads vêm de antes da interrupção do script.
4. Estas medidas são do `kyle51`; as do TP1 são do `kyle05`.
5. O enunciado fala em `SIZE/NbThreads` linhas por section. Usamos `SIZE/4`, porque há 4 sections; a confirmar com o professor.
