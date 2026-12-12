# Exercício 1 – Sections + Tasks: explicação dos resultados

> **Estado:** resultados parciais. Das 108 medidas previstas, 29 estão aqui: todas as de 1 e 2 threads e o começo das de 4 threads. As 14 primeiras (1 thread e boucle `i` com 2 threads) foram feitas antes de uma interrupção do script; as outras 15, depois da retomada, no mesmo nó. O que depende das outras está na seção 8.

Condições: nó `kyle51`, 30/11/2026, matrizes 4096 × 4096, `gcc -O3 -funroll-loops`, cada teste feito 2 vezes.

## 1. O que o exercício pede

Adicionar ao TP1 um kernel em que alguns threads **criam** tasks e todos os threads as **executam**. O ponto de partida é o kernel `ikj`. Depois é preciso verificar os resultados e medir o desempenho variando:

- o número de threads (`-nt`);
- o número de linhas de C por task (`LPT`).

## 2. Como o kernel 5 funciona

1. `#pragma omp parallel` cria os threads uma única vez.
2. `#pragma omp sections` distribui 4 sections. Cada uma é executada por um só thread e cuida de 4096 / 4 = **1024 linhas** de C.
3. A section não calcula diretamente: ela cria uma task para cada pacote de `LPT` linhas.
4. Os threads que não têm section vão para a barreira do fim do `sections` e executam tasks enquanto esperam.
5. A barreira só termina quando todas as tasks acabaram.

Cada linha de C pertence a uma única task. Por isso não há conflito de escrita e não é preciso `reduction` nem `critical`.

| LPT | Tasks por section | Tasks no total | Operações por task | Duração de uma task* |
|---:|---:|---:|---:|---:|
| 1 | 1024 | 4096 | 33,6 milhões | 12 ms |
| 4 | 256 | 1024 | 134 milhões | 49 ms |
| 16 | 64 | 256 | 537 milhões | 195 ms |
| 64 | 16 | 64 | 2,1 bilhões | 0,78 s |
| 256 | 4 | 16 | 8,6 bilhões | 3,1 s |

\* Calculada, não medida: operações ÷ 2,76 Gflops (média da boucle `i` com 1 thread).

## 3. O resultado está correto

**Por que verificar:** um código paralelo errado pode ser rápido e dar números errados. Os erros possíveis seriam linhas esquecidas (valor 0), linhas calculadas duas vezes (valor dobrado, por causa do `+=`) ou dois threads escrevendo no mesmo elemento.

**Referência:** kernel 3 com 1 thread.

| Elemento | Valor |
|---|---:|
| `C[0][4095]` | 93824978255872 |
| `C[2048][2048]` | 288324178237456384 |
| `C[4095][0]` | 576273113772195840 |

**Testes no kyle51:** LPT = 1, 7 e 16, com 1, 4 e 5 threads. As 9 combinações deram os mesmos 3 valores.

- **LPT = 7** não divide 1024: são 146 tasks de 7 linhas e uma de 2. Testa se as linhas que sobram são calculadas.
- **5 threads** é mais do que as 4 sections: pelo menos um thread só executa tasks.

**Limite do teste:** são 3 elementos entre 16,8 milhões, mostrados em precisão simples. Para reforçar, a matriz C **inteira** foi comparada com a do kernel 3 em um PC (tamanho 1027, LPT = 7, com 1, 3, 4, 5, 12 e 20 threads), e era idêntica.

## 4. Medidas com 1 thread

| Versão | 1ª (Gflops) | 2ª (Gflops) | Média | Diferença entre as duas |
|---|---:|---:|---:|---:|
| boucle `i` (kernel 3) | 2,81 | 2,70 | 2,76 | 4,0 % |
| tasks, LPT = 1 | 2,86 | 2,70 | 2,78 | 5,9 % |
| tasks, LPT = 4 | 2,77 | 2,72 | 2,74 | 1,9 % |
| tasks, LPT = 16 | 2,80 | 2,85 | 2,83 | 1,9 % |
| tasks, LPT = 64 | 2,69 | 2,71 | 2,70 | 0,7 % |
| tasks, LPT = 256 | 2,86 | 2,72 | 2,79 | 5,2 % |

A diferença é (maior − menor) / menor.

## 5. As tasks não têm custo mensurável com 1 thread

As médias vão de 2,70 a 2,83 Gflops, 4,7 % entre a menor e a maior. Duas execuções **do mesmo teste** já diferem em até 5,9 %. A diferença entre as versões fica, portanto, dentro da variação das medidas.

Consequências:

- Não dá para dizer que LPT = 16 é o melhor, mesmo tendo a maior média.
- Os valores não seguem uma tendência: LPT = 1 (2,78) e LPT = 256 (2,79) são praticamente iguais. Se criar tasks fosse caro, LPT = 1 seria claramente o mais lento.
- O kernel 5 não é mais rápido nem mais lento que a boucle `i`.

Com 1 thread não há paralelismo: este teste só mede o custo adicionado por `sections` + `task`.

## 6. Por que as tasks não custam nada aqui

A menor task possível calcula uma linha de C:

```
2 operações × 4096 (k) × 4096 (j) = 33 554 432 operações
33 554 432 / 2,76 Gflops ≈ 12 ms
```

Criar e distribuir uma task costuma custar da ordem de microssegundos ou menos. Esse valor é uma ordem de grandeza usual e **não foi medido aqui**. Supondo 1 µs por task, as 4096 tasks de LPT = 1 custariam:

```
4096 × 1 µs ≈ 4 ms, em um cálculo de cerca de 50 s  →  menos de 0,01 %
```

É a noção de **grão**: cada task faz muito cálculo em comparação com o custo de gerenciá-la. No TP1, a boucle `j` mostra o caso oposto: cada `omp for` fazia só 4096 iterações e era seguido de uma barreira, 16,8 milhões de vezes.

## 7. Medidas com 2 e 4 threads

Em toda esta seção, o speedup usa a mesma referência: a boucle `i` com 1 thread (média de 2,76 Gflops). Eficiência = speedup ÷ número de threads.

### 2 threads (completo)

| Versão | 1ª (Gflops) | 2ª (Gflops) | Média | Diferença entre as duas | Speedup | Eficiência |
|---|---:|---:|---:|---:|---:|---:|
| boucle `i` | 5,45 | 5,04 | 5,25 | 8,2 % | 1,90 | 95 % |
| tasks, LPT = 1 | 5,23 | 5,68 | 5,46 | 8,7 % | 1,98 | 99 % |
| tasks, LPT = 4 | 5,84 | 5,76 | 5,80 | 1,4 % | 2,10 | 105 % |
| tasks, LPT = 16 | 5,58 | 5,52 | 5,55 | 1,1 % | 2,01 | 101 % |
| tasks, LPT = 64 | 5,78 | 5,76 | 5,77 | 0,4 % | 2,09 | 105 % |
| tasks, LPT = 256 | 5,63 | 5,79 | 5,71 | 2,9 % | 2,07 | 104 % |

- **As duas versões dobram o desempenho, aproximadamente.** As linhas de C são independentes, e 2 threads exigem pouco da memória.
- **As tasks aparecem 4,0 a 10,5 % acima da boucle `i`, mas isso não prova que são mais rápidas.** As medidas da boucle `i` foram feitas antes da interrupção do script, e as do kernel 5 depois da retomada. As condições da máquina podem ter mudado entre as duas. Além disso, a própria boucle `i` varia 8 %.
- **Eficiências acima de 100 %** também devem ser lidas com cuidado: a referência de 1 thread é da primeira execução e varia 4 %.
- **Nenhum LPT se destaca:** as médias não sobem nem descem de forma regular com o LPT.

### 4 threads (incompleto)

| Versão | 1ª (Gflops) | 2ª (Gflops) | Média | Diferença entre as duas | Speedup | Eficiência |
|---|---:|---:|---:|---:|---:|---:|
| boucle `i` | 9,66 | 9,38 | 9,52 | 3,0 % | 3,45 | 86 % |
| tasks, LPT = 1 | 9,52 | 9,78 | 9,65 | 2,7 % | 3,50 | 87 % |
| tasks, LPT = 4 | 9,56 | – | 9,56 (uma só) | – | 3,47 | 87 % |

Aqui as duas versões foram medidas **depois da retomada**, então a comparação entre elas é mais confiável. As tasks ficam a 1,4 % ou menos da boucle `i`, abaixo da variação das medidas (cerca de 3 %): **empatam**. Isso reforça que a vantagem vista com 2 threads pode vir das condições de medida.

A eficiência cai para 86 a 87 % com 4 threads, contra 95 % ou mais com 2. Como as duas versões chegam ao mesmo nível com 4 threads, essa perda não parece vir das tasks. É compatível com a disputa pela memória discutida no TP1, mas isso não foi medido aqui.

## 8. O que ainda falta concluir

### Perguntas em aberto

1. Qual LPT é o melhor com muitos threads?
2. As tasks são mais rápidas que a boucle `i` com muitos threads? Até 4 threads, não há diferença comprovada.
3. Qual é o número ótimo de threads?

### O que esperar (previsão, não medida)

O número de tasks limita o paralelismo. Com tasks de mesma duração, o último lote pode deixar threads parados. A eficiência máxima permitida só por esse efeito é (T / n) / ⌈T / n⌉, com T tasks e n threads:

| LPT (tasks) | 16 threads | 24 threads | 31 threads | 32 threads |
|---|---:|---:|---:|---:|
| 1 (4096) | 100 % | 99,8 % | 99,3 % | 100 % |
| 4 (1024) | 100 % | 99,2 % | 97,2 % | 100 % |
| 16 (256) | 100 % | 97,0 % | 91,8 % | 100 % |
| 64 (64) | 100 % | 88,9 % | 68,8 % | 100 % |
| 256 (16) | 100 % | 66,7 % | 51,6 % | 50,0 % |

Assim, espera-se que:

- **LPT = 256** pare de melhorar a partir de 16 threads, porque só existem 16 tasks;
- **LPT = 64** perca bastante com 31 threads: 64 = 2 × 31 + 2, e as 2 tasks que sobram exigem um terceiro lote quase vazio;
- **LPT = 1 ou 4** sejam as escolhas mais seguras, já que o custo das tasks é desprezível;
- as tasks **empatem** com a boucle `i` até 16 threads, pois o cálculo é regular;
- as tasks possam **ajudar** perto de 32 threads ou mais: um thread atrasado pega menos tasks, enquanto no `parallel for` estático todos esperam por ele.

O limite de memória discutido no TP1 também vale aqui: as tasks mudam a distribuição do trabalho, não o número de acessos a B.

### Cuidado na comparação

As medidas do TP1 foram feitas no `kyle05` e estas no `kyle51`. O kernel 5 só deve ser comparado com a boucle `i` **deste arquivo de resultados**. Para a comparação com 2 threads ser justa, falta remedir a boucle `i` com 1 e 2 threads depois da retomada.

## 9. Resumo

| Afirmação | Situação |
|---|---|
| O kernel 5 dá resultados corretos | Verificado (9 combinações) |
| As tasks não têm custo mensurável com 1 thread | Medido |
| O motivo é o grão grande das tasks | Calculado; custo de uma task não medido |
| Speedup com 2 threads: cerca de 1,9 (boucle `i`) e 2,0 a 2,1 (tasks) | Medido, em momentos diferentes |
| Speedup com 4 threads: cerca de 3,5 nas duas versões | Medido (tasks: só LPT = 1 e 4) |
| Tasks mais rápidas que a boucle `i` com 2 threads | Não comprovado |
| Melhor LPT com muitos threads | Falta medir |
| Tasks contra boucle `i` com muitos threads | Falta medir |
| Número ótimo de threads | Falta medir |
