# Cálculo Numérico Aplicado

Repositório de códigos da disciplina, com as atividades práticas e os Programas para Casa (PPC) desenvolvidos ao longo do semestre.

| | |
|---|---|
| **Instituição** | Universidade de Brasília (UnB) |
| **Faculdade** | Faculdade de Tecnologia |
| **Departamento** | Departamento de Engenharia Mecânica |
| **Disciplina** | ENM0227 - Cálculo Numérico Aplicado |
| **Semestre** | 2026/2 |
| **Docente** | Prof. Rafael Gabler Gontijo |
| **Discente** | Esther Barros Gomes |

## Por que estudar métodos numéricos?

Poucos problemas reais têm solução analítica. Equações como a de Manning para escoamento em canais ou o balanço térmico com radiação (que envolve $`T^4`$) não podem ser resolvidas isolando a incógnita com álgebra. Os métodos numéricos substituem a solução exata por uma sequência de aproximações que se aproximam dela, com erro controlado. Estudar esses métodos "por dentro", escrevendo cada algoritmo, ensina não só a obter uma resposta, mas a julgar se ela é confiável: quão rápido o método converge, quanto custa cada iteração e em que condições ele falha.

Este repositório reúne essas implementações, cada uma acompanhada de documentação com o problema, a fundamentação matemática, o algoritmo e a validação dos resultados.

## Topologia do repositório

```
Calculo-Numerico-Aplicado/
├── README.md                           Este arquivo (README externo)
├── .gitignore                          Arquivos que o Git deve ignorar (cache do Python)
├── PPC_01_Sedimentacao_Esfera_RK4/     PPC1: Runge-Kutta de 4ª ordem (sedimentação de uma esfera)
├── PPC_02_Bairstow_Fractal/            PPC2: método de Bairstow e fractal de Bairstow
├── PPC_03_Conducao_Transiente_UO2/     PPC3: diferenças finitas implícitas + algoritmo de Thomas
├── PPC_04_Aclive_Maximo_Barra/         PPC4: aclive máximo (gradiente descendente) em uma barra aquecida
├── Atividades_Praticas/                Atividades de prática propostas em aula (não são PPCs)
│   ├── 01_Bissecao_Falsa_Posicao/      Raízes de funções por métodos intervalares
│   ├── 02_Newton_Secante/              Raízes de funções por métodos abertos
│   ├── 03_Newton_Sistemas_Tubulacoes/  Sistemas de equações não lineares
│   ├── 04_Muller_Canal_Critico/        Raízes (reais e complexas) pelo método de Müller
│   ├── 05_Eliminacao_Gaussiana/        Sistemas lineares: eliminação ingênua e com pivoteamento
│   ├── 06_Inversao_Matricial_LU/       Inversão de matriz por decomposição LU
│   ├── 07_Gauss_Seidel_Placa/          Sistemas lineares por método iterativo (Gauss-Seidel)
│   └── 08_Otimizacao_Isolamento_Termico/  Otimização unidimensional: razão áurea e interpolação quadrática
├── Extras/                             Códigos extracurriculares feitos por iniciativa própria
└── Guias_Python/                       Guia pessoal de consulta do básico de Python
```

Os PPCs ficam na raiz, um diretório por programa (`PPC_01`, `PPC_02`, ...), e os próximos serão adicionados à medida que forem entregues. Cada PPC tem também a pasta `docs/` com a Atividade para Casa (APC) correspondente, resolvida.

Cada diretório de atividade ou PPC é isolado e contém o código-fonte, um `README.md` interno (problema, matemática, dicionário de variáveis, execução e validação) e a pasta `outputs/` com os resultados e figuras gerados.

### Programas para Casa (PPC)

| Pasta | Problema físico | Métodos | Resultado principal |
|---|---|---|---|
| [`PPC_01_Sedimentacao_Esfera_RK4`](PPC_01_Sedimentacao_Esfera_RK4) | Esfera caindo em fluido a baixo Reynolds (equação adimensionalizada, Stokes e Oseen) | Runge-Kutta de 4ª ordem | ordem observada 4,01; $`v^* = 0{,}632121`$ em $`t^* = St`$; instável para $`h/St \ge 3`$ |
| [`PPC_02_Bairstow_Fractal`](PPC_02_Bairstow_Fractal) | Polinômio característico de um sistema massa-mola-amortecedor | Bairstow (grau arbitrário) e fractal de Bairstow | $`\lambda = -2{,}151388 \pm 4{,}109186\,i`$ e $`-0{,}348612 \pm 1{,}834282\,i`$ |
| [`PPC_03_Conducao_Transiente_UO2`](PPC_03_Conducao_Transiente_UO2) | Condução transiente 1D em uma placa de combustível nuclear (UO₂) com geração interna | Diferenças finitas, Euler implícito e algoritmo de Thomas | permanente: 965,00 °C no centro e 340,00 °C na superfície; $`\tau_1 = 8{,}50`$ s |
| [`PPC_04_Aclive_Maximo_Barra`](PPC_04_Aclive_Maximo_Barra) | Potências de 20 aquecedores para aproximar um perfil de temperatura em uma barra | Aclive máximo com passo ótimo e algoritmo de Thomas | 133 iterações no caso base ($`\lambda = 0{,}02`$); 27 a 1203 conforme $`\lambda`$ |

### Atividades práticas

| Pasta | Problema físico | Métodos | Resultado principal |
|---|---|---|---|
| [`01_Bissecao_Falsa_Posicao`](Atividades_Praticas/01_Bissecao_Falsa_Posicao) | Profundidade da lâmina d'água em um canal aberto (equação de Manning) | Bisseção e falsa posição | $`H = 0{,}702293`$ m; 22 e 7 iterações |
| [`02_Newton_Secante`](Atividades_Praticas/02_Newton_Secante) | Temperatura de equilíbrio de uma superfície com convecção e radiação | Newton-Raphson e secante | $`T = 409{,}361573`$ K; 5 e 5 iterações |
| [`03_Newton_Sistemas_Tubulacoes`](Atividades_Praticas/03_Newton_Sistemas_Tubulacoes) | Divisão de vazão em dois ramos de tubulação em paralelo | Newton-Raphson para sistemas (regra de Cramer) | $`Q_1 = 0{,}034240`$ e $`Q_2 = 0{,}015760`$ m³/s; 4 iterações |
| [`04_Muller_Canal_Critico`](Atividades_Praticas/04_Muller_Canal_Critico) | Profundidade crítica em um canal trapezoidal (polinômio de sexta ordem) | Müller | $`H_c = 1{,}171045`$ m; 5 iterações; $`Fr^2 = 1{,}000000`$ |
| [`05_Eliminacao_Gaussiana`](Atividades_Praticas/05_Eliminacao_Gaussiana) | Rede de cinco reatores de mistura (05a) e estrutura de barras articuladas (05b) | Eliminação gaussiana ingênua e com pivoteamento parcial | $`c_3 = 19{,}0566`$ mg/m³, 115 FLOPs; barras quase paralelas são mal condicionadas |
| [`06_Inversao_Matricial_LU`](Atividades_Praticas/06_Inversao_Matricial_LU) | Flexibilidade de uma estrutura de cinco nós ligados por molas | Decomposição LU e inversão coluna a coluna | $`\lVert KC - I \rVert_{\max} = 6{,}7\times10^{-16}`$; $`u_2 = 106{,}838`$ mm |
| [`07_Gauss_Seidel_Placa`](Atividades_Praticas/07_Gauss_Seidel_Placa) | Condução de calor em uma placa 2D (equação de Laplace) | Gauss-Seidel (malha 2D e sistema genérico com relaxamento) | $`T_{centro} = 40{,}0000`$ °C; 56, 178 e 598 iterações ($`n = 5, 10, 20`$) |
| [`08_Otimizacao_Isolamento_Termico`](Atividades_Praticas/08_Otimizacao_Isolamento_Termico) | Espessura de isolante de custo mínimo em uma tubulação (energia perdida + isolante) | Razão áurea e interpolação quadrática | $`e^* = 72{,}06`$ mm; custo mínimo de R\$ 21 827,17; 28 e 8 avaliações de $`C`$ |

### Guia rápido: onde está cada método

| Método | Arquivo | Função | Precisa de |
|---|---|---|---|
| Bisseção | `Atividades_Praticas/01_Bissecao_Falsa_Posicao/metodos_intervalares.py` | `bissecao(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes)` | intervalo com mudança de sinal |
| Falsa posição | `Atividades_Praticas/01_Bissecao_Falsa_Posicao/metodos_intervalares.py` | `falsa_posicao(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes)` | intervalo com mudança de sinal |
| Newton-Raphson | `Atividades_Praticas/02_Newton_Secante/metodos_abertos.py` | `newton_raphson(funcao, derivada, chute_inicial, tolerancia, max_iteracoes)` | chute inicial e derivada analítica |
| Secante | `Atividades_Praticas/02_Newton_Secante/metodos_abertos.py` | `secante(funcao, chute_anterior, chute_atual, tolerancia, max_iteracoes)` | dois chutes iniciais |
| Newton-Raphson para sistemas 2x2 | `Atividades_Praticas/03_Newton_Sistemas_Tubulacoes/metodos_sistemas.py` | `newton_raphson_sistema_2x2(funcoes, jacobiana, chute_x1, chute_x2, tolerancia, max_iteracoes)` | chutes iniciais e Jacobiana analítica |
| Regra de Cramer 2x2 | `Atividades_Praticas/03_Newton_Sistemas_Tubulacoes/metodos_sistemas.py` | `resolver_cramer_2x2(a, b, c, d, r1, r2)` | matriz 2x2 e termos independentes |
| Müller | `Atividades_Praticas/04_Muller_Canal_Critico/metodo_muller.py` | `muller(funcao, x0, x1, x2, tolerancia, max_iteracoes)` | três chutes iniciais (aceita raízes complexas) |
| Eliminação gaussiana ingênua | `Atividades_Praticas/05_Eliminacao_Gaussiana/sistemas_lineares.py` | `eliminacao_ingenua(matriz_A, vetor_b, tolerancia_pivo)` | matriz densa n x n e vetor $`b`$ |
| Eliminação gaussiana com pivoteamento parcial | `Atividades_Praticas/05_Eliminacao_Gaussiana/sistemas_lineares.py` | `eliminacao_pivoteamento_parcial(matriz_A, vetor_b, tolerancia_pivo)` | matriz densa n x n e vetor $`b`$ |
| Decomposição LU | `Atividades_Praticas/06_Inversao_Matricial_LU/decomposicao_lu.py` | `decomposicao_lu(matriz, tolerancia_pivo)` | matriz quadrada sem necessidade de troca de linhas |
| Inversa por LU | `Atividades_Praticas/06_Inversao_Matricial_LU/decomposicao_lu.py` | `inversa_por_lu(matriz, tolerancia_pivo)` | matriz quadrada inversível |
| Gauss-Seidel em malha 2D (Laplace) | `Atividades_Praticas/07_Gauss_Seidel_Placa/gauss_seidel.py` | `gauss_seidel_malha_2d(temperaturas_iniciais, tolerancia, max_iteracoes)` | malha quadrada com contorno e chute inicial |
| Gauss-Seidel para $`Ax = b`$ (com relaxamento) | `Atividades_Praticas/07_Gauss_Seidel_Placa/gauss_seidel.py` | `gauss_seidel_sistema(matriz_A, vetor_b, tolerancia, max_iteracoes, relaxamento)` | matriz sem zeros na diagonal (convergência garantida se diagonalmente dominante) |
| Runge-Kutta de 4ª ordem (um passo) | `PPC_01_Sedimentacao_Esfera_RK4/metodo_runge_kutta.py` | `passo_rk4(funcao, tempo, valor, passo)` | $`dv/dt = f(t, v)`$ e passo |
| Runge-Kutta de 4ª ordem (trajetória) | `PPC_01_Sedimentacao_Esfera_RK4/metodo_runge_kutta.py` | `integrar_rk4(funcao, valor_inicial, tempo_inicial, tempo_final, passo)` | EDO de 1ª ordem com valor inicial |
| Bairstow (todas as raízes de um polinômio) | `PPC_02_Bairstow_Fractal/metodo_bairstow.py` | `bairstow(coeficientes, r0, s0, tolerancia, max_iteracoes)` | coeficientes reais e chute $`(r_0, s_0)`$ |
| Fractal de Bairstow | `PPC_02_Bairstow_Fractal/fractal_bairstow.py` | `varrer_plano(coeficientes, limite_r, limite_s, resolucao, tolerancia, max_iteracoes)` | polinômio e janela no plano $`(r_0, s_0)`$ |
| Algoritmo de Thomas (fatoração LU tridiagonal) | `PPC_03_Conducao_Transiente_UO2/algoritmo_thomas.py` | `thomas_fatorar(e, f, g)` e `thomas_resolver(e_lu, f_lu, g, r)` | matriz tridiagonal; a fatoração é feita uma vez e reutilizada |
| Aclive máximo (gradiente descendente com passo ótimo) | `PPC_04_Aclive_Maximo_Barra/gradiente_descendente.py` | `gradiente_descendente(sistema, peso_lambda)` | função quadrática com sistema tridiagonal pronto (`modelo_termico.py`) |
| Razão áurea (minimização 1D) | `Atividades_Praticas/08_Otimizacao_Isolamento_Termico/metodos_otimizacao.py` | `razao_aurea(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes)` | intervalo que contém um único mínimo |
| Interpolação quadrática (minimização 1D) | `Atividades_Praticas/08_Otimizacao_Isolamento_Termico/metodos_otimizacao.py` | `interpolacao_quadratica(funcao, x1, x2, x3, tolerancia, max_iteracoes, parar_pelo_vertice)` | três pontos com $`f(x_2) < f(x_1)`$ e $`f(x_2) < f(x_3)`$ |

Todos os métodos são genéricos (servem para qualquer $`f(x)`$ ou qualquer sistema do tamanho indicado) e devolvem a aproximação final e, conforme o método, o histórico de iterações e um indicador de convergência.

## Como executar

Requisitos:

- **Python 3** (testado com Python 3.13). Os métodos e as simulações usam apenas a biblioteca padrão (`math`, `cmath`, `os`, `random`); os vetores e matrizes são listas Python.
- **matplotlib**, somente para os scripts `graficos.py` que geram as figuras (`pip install matplotlib`).
- `numpy` só é usado em um arquivo da pasta `Extras/` (`PlacaRetangularGaussSeidel.py`).

Cada atividade e cada PPC são executados de dentro da sua pasta (ou da raiz, informando o caminho):

```bash
cd Atividades_Praticas/01_Bissecao_Falsa_Posicao
python main.py        # simulação e relatório em outputs/resultados.txt
python graficos.py    # figuras em outputs/
```

As instruções detalhadas de cada programa estão no `README.md` da respectiva pasta. Nos PPCs, as saídas (`outputs/`) e a Atividade para Casa resolvida (`docs/`) ficam na própria pasta do PPC.

## Convenções de código

Seguindo o Manual de Boas Práticas da disciplina:

- Somente funcionalidades matemáticas básicas e gráficos (`matplotlib`); nenhuma função pronta que resolva diretamente o problema numérico.
- Nomes de variáveis autoexplicativos, código comentado e sem variáveis não utilizadas.
- Sem repetição de lógica: o problema físico fica em um módulo próprio e os métodos em outro, de modo que o mesmo problema é resolvido por métodos diferentes sem duplicar código.
- Cada método é uma função genérica, separada do problema, e todos os resultados são verificados contra uma referência (solução analítica, dados do enunciado ou outro método) na seção de validação do README de cada pasta.

## Bibliografia geral

- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. McGraw-Hill, 2008.
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Plano de Ensino: ENM0227 - Cálculo Numérico Aplicado*. Semestre 2026/2.
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Manual de boas práticas: Cálculo Numérico Aplicado*. Brasília, 2026.
