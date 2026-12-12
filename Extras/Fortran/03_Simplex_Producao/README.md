# Fortran 03 - Programação Linear pelo Método SIMPLEX: Plano de Produção de Lucro Máximo

> Otimização **com restrições**: o lucro é uma função linear, e o máximo fica sempre num vértice da região viável. O SIMPLEX anda de vértice em vértice, sempre aumentando o lucro, até não haver mais como melhorar.

## 1. Resumo operacional

Uma refinaria produz dois tipos de gás: $`x_1`$ (regular) e $`x_2`$ (premium), em toneladas por semana. O lucro é de 150 por tonelada de regular e 175 por tonelada de premium. A produção é limitada pelo gás bruto disponível, pelas horas de produção e pela capacidade de armazenamento de cada produto:

```math
\begin{aligned}
\text{maximizar}\quad & Z = 150\,x_1 + 175\,x_2 \\
\text{sujeito a}\quad & 7\,x_1 + 11\,x_2 \le 77 \quad \text{(gás bruto, } 10^3\ \text{m}^3\text{)} \\
& 10\,x_1 + 8\,x_2 \le 80 \quad \text{(horas de produção)} \\
& x_1 \le 9, \qquad x_2 \le 6 \quad \text{(armazenamento, t)} \\
& x_1,\ x_2 \ge 0
\end{aligned}
```

O programa resolve o problema pelo método SIMPLEX em forma de tableau, grava o tableau de cada iteração e o caminho de vértices percorrido.

## 2. Fundamentação matemática

**Forma padrão.** Cada restrição "≤" ganha uma **variável de folga** $`s_i \ge 0`$, que mede a sobra do recurso e transforma a desigualdade em igualdade: $`7x_1 + 11x_2 + s_1 = 77`$, e assim por diante. São 4 equações e 6 incógnitas ($`x_1, x_2, s_1, \dots, s_4`$).

**Solução básica.** Fixando 2 variáveis em zero (as **não básicas**), as 4 equações dão as outras 4 (as **básicas**). Cada solução básica viável é um vértice da região viável. Como $`Z`$ é linear, o ótimo está num vértice.

**Tableau.** As linhas guardam as restrições e, na última, a função objetivo escrita como $`Z - 150x_1 - 175x_2 = 0`$. A cada iteração:

1. **Variável que entra:** a coluna com o coeficiente **mais negativo** na linha de $`Z`$. Aumentá-la é o que mais aumenta o lucro por unidade.
2. **Variável que sai:** a linha com a **menor razão** $`b_i / a_{ij}`$ entre os $`a_{ij} > 0`$. É a restrição que primeiro "trava" o crescimento da variável que entra; escolher outra levaria a um ponto fora da região viável.
3. **Pivoteamento:** eliminação de Gauss-Jordan na coluna que entra (o pivô vira 1, e o resto da coluna vira 0).

O método para quando a linha de $`Z`$ não tem coeficientes negativos: nenhuma troca aumenta o lucro, e o vértice atual é o ótimo. Se a coluna que entra não tiver nenhum $`a_{ij} > 0`$, o lucro cresce sem limite (problema ilimitado).

## 3. Algoritmo implementado

1. `montar_tableau`: restrições, folgas (coeficiente 1 na própria linha) e linha de $`Z`$. No começo, as folgas são as variáveis básicas (vértice $`x = 0`$).
2. Laço do SIMPLEX:
   - `coluna_que_entra()`: coeficiente mais negativo da linha de $`Z`$; devolve 0 se não houver (ótimo, `exit`);
   - `linha_que_sai(coluna)`: teste da menor razão; devolve 0 se o problema for ilimitado;
   - `pivotear(linha, coluna)`: Gauss-Jordan e troca da variável básica.
3. `ler_solucao`: as variáveis básicas valem o lado direito da sua linha; as não básicas valem zero.

## 4. Organização da pasta

```
03_Simplex_Producao/
├── README.md                Este arquivo
├── simplex.f90              Programa principal (Fortran 90)
├── graficos.py              Figura a partir das saídas (Python + matplotlib)
└── outputs/
    ├── resultados.txt       Tableau de cada iteração, solução e folgas
    ├── caminho_simplex.dat  iteração, x1, x2 e Z de cada vértice visitado
    └── regiao_viavel.png    Figura da seção 9
```

## 5. Dicionário de variáveis

| Variável no código | Significado | Unidade | Tipo |
|---|---|---|---|
| `n_restricoes`, `n_variaveis` | número de restrições (4) e de variáveis de decisão (2) | - | `integer, parameter` |
| `n_colunas` | colunas do tableau: variáveis, folgas e lado direito | - | `integer, parameter` |
| `linha_z` | índice da linha da função objetivo | - | `integer, parameter` |
| `tolerancia` | "zero" numérico nas comparações | - | `real*8, parameter` |
| `tableau(i,j)` | tableau do SIMPLEX | - | `real*8`, matriz 5×7 |
| `variavel_basica(i)` | coluna da variável básica da linha $`i`$ | - | `integer`, vetor(4) |
| `solucao(j)` | $`x_1`$ e $`x_2`$ no vértice atual | t | `real*8`, vetor(2) |
| `coluna_entra`, `linha_sai` | variável que entra na base e linha que sai | - | `integer` |
| `iteracao` | contador de trocas de base | - | `integer` |
| `razao`, `menor_razao` | $`b_i/a_{ij}`$ e o menor deles (em `linha_que_sai`) | t | `real*8` |
| `pivo`, `fator` | elemento pivô e multiplicador de Gauss-Jordan | - | `real*8` |

## 6. Dependências e bibliotecas

- `simplex.f90`: compilador Fortran 90 (testado com o `gfortran`). Nenhuma biblioteca externa.
- `graficos.py`: Python 3 e **matplotlib** (`pip install matplotlib`), só para a figura.

## 7. Entradas e saídas (I/O)

- **Entradas:** nenhuma; os coeficientes estão em `montar_tableau`. Para outro problema de maximização com restrições "≤" e lado direito não negativo, basta mudar as dimensões e essa sub-rotina.
- **Saídas:** os arquivos de `outputs/` listados na seção 4. Na tela, $`x_1`$, $`x_2`$ e $`Z`$ ótimos.

## 8. Procedimentos de execução

```bash
cd Extras/Fortran/03_Simplex_Producao
gfortran -Wall simplex.f90 -o simplex
./simplex                      # Windows (PowerShell): .\simplex.exe
python graficos.py             # gera outputs/regiao_viavel.png
```

## 9. Resultados

| Iteração | Entra | Sai (linha) | Vértice $`(x_1, x_2)`$ [t] | Lucro $`Z`$ |
|---|---|---|---|---|
| 0 | - | - | (0; 0) | 0 |
| 1 | $`x_2`$ | 4 (armazenamento de premium) | (0; 6) | 1050,00 |
| 2 | $`x_1`$ | 1 (gás bruto) | (1,5714; 6) | 1285,71 |
| 3 | $`s_4`$ | 2 (horas de produção) | **(4,8889; 3,8889)** | **1413,89** |

**Plano ótimo:** 4,889 t de gás regular e 3,889 t de premium por semana, com lucro $`Z = 1413{,}89`$. As folgas no ótimo mostram o que limita a produção: o gás bruto e as horas são usados por inteiro ($`s_1 = s_2 = 0`$), e ainda sobra espaço de armazenamento ($`s_3 = 4{,}11`$ t e $`s_4 = 2{,}11`$ t). Para lucrar mais, a refinaria precisaria de mais gás bruto ou de mais horas, e não de mais tanques.

![Região viável e caminho do SIMPLEX](outputs/regiao_viavel.png)

Na iteração 3 entra a folga $`s_4`$: a produção de premium deixa de estar no limite do tanque (6 t) e cai para 3,889 t. Isso libera gás bruto para o regular, que rende mais por unidade de gás bruto ($`150/7 \approx 21{,}4`$ contra $`175/11 \approx 15{,}9`$), até as horas de produção também se esgotarem.

## 10. Validação metodológica

- **Método gráfico (enumeração de vértices):** as interseções das retas de restrição dois a dois que satisfazem todas as restrições são (0; 0), (8; 0), (0; 6), (1,5714; 6) e (4,8889; 3,8889), com lucros 0, 1200, 1050, 1285,71 e 1413,89. O maior é o vértice encontrado pelo SIMPLEX. Em frações exatas: $`x_1 = 44/9`$, $`x_2 = 35/9`$ e $`Z = 12\,725/9`$.
- **Folgas:** substituindo o ótimo nas restrições, $`7x_1 + 11x_2 = 77`$ e $`10x_1 + 8x_2 = 80`$ (ativas), $`9 - x_1 = 4{,}111`$ e $`6 - x_2 = 2{,}111`$, iguais às folgas impressas pelo programa.
- **Referência:** é o exemplo de programação linear de Chapra e Canale, cuja resposta é a mesma.

## 11. Bibliografia específica

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008.
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Otimização com restrições: programação linear, método gráfico e método SIMPLEX.)
