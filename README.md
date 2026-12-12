# Cálculo Numérico Aplicado

Repositório de códigos da disciplina, com as atividades práticas e os Programas para Casa (PPC) desenvolvidos ao longo do semestre e, na pasta `Extras/`, códigos extracurriculares, entre eles dez programas em Fortran que cobrem os temas da otimização às equações diferenciais parciais.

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
├── .gitignore                          Arquivos que o Git deve ignorar (cache do Python e executáveis do Fortran)
├── PPC_01_Sedimentacao_Esfera_RK4/     PPC1: Runge-Kutta de 4ª ordem (sedimentação de uma esfera)
├── PPC_02_Bairstow_Fractal/            PPC2: método de Bairstow e fractal de Bairstow
├── PPC_03_Conducao_Transiente_UO2/     PPC3: diferenças finitas implícitas + algoritmo de Thomas
├── PPC_04_Aclive_Maximo_Barra/         PPC4: aclive máximo (gradiente descendente) em uma barra aquecida
├── PPC_Surpresa_Gauss_Seidel_Placa/    PPC surpresa: Gauss-Seidel em uma placa 2D (equação de Laplace)
├── Atividades_Praticas/                Atividades de prática propostas em aula (não são PPCs)
│   ├── 01_Bissecao_Falsa_Posicao/      Raízes de funções por métodos intervalares
│   ├── 02_Newton_Secante/              Raízes de funções por métodos abertos
│   ├── 03_Newton_Sistemas_Tubulacoes/  Sistemas de equações não lineares
│   ├── 04_Muller_Canal_Critico/        Raízes (reais e complexas) pelo método de Müller
│   ├── 05_Eliminacao_Gaussiana/        Sistemas lineares: eliminação ingênua e com pivoteamento
│   ├── 06_Inversao_Matricial_LU/       Inversão de matriz por decomposição LU
│   └── 07_Otimizacao_Isolamento_Termico/  Otimização unidimensional: razão áurea e interpolação quadrática
└── Extras/                             Códigos extracurriculares feitos por iniciativa própria
    ├── Fortran/                        Métodos da disciplina em Fortran 90, no padrão do Manual
    │   ├── 01_Razao_Aurea_Isolamento/      Otimização 1D (mesmo problema da Atividade 07)
    │   ├── 02_Gradiente_Conjugado_Molas/   Otimização multidimensional: aclive x gradiente conjugado
    │   ├── 03_Simplex_Producao/            Programação linear (SIMPLEX)
    │   ├── 04_Regressao_Minimos_Quadrados/ Regressão linear e exponencial linearizada
    │   ├── 05_Interpolacao_Newton_Spline/  Interpolação: Newton e spline cúbica
    │   ├── 06_Integracao_Trapezio_Simpson/ Integração numérica
    │   ├── 07_Euler_RK4_Resfriamento/      EDO: Euler x RK4 e ordem observada
    │   ├── 08_RK4_Sistema_Massa_Mola/      Sistema de EDOs por RK4
    │   ├── 09_Liebmann_Placa_Laplace/      EDP elíptica: Liebmann, Dirichlet e Neumann
    │   └── 10_Resfriamento_Transformador/  Regressão + RK4 + integração num só problema
    └── Python/                         Programas em Python de estudo, documentados em Python/README.md
        ├── bomba_centrifuga/               Seleção de bomba: sistema linear, raízes e otimização 1D
        ├── bairstow_generico.py            Bairstow e fractal de Bairstow de x^5 - 1
        ├── razao_aurea_interpolacao_quadratica.py   Otimização 1D genérica (dois métodos)
        └── placa_retangular_gauss_seidel.py         Laplace em uma placa 2 m x 1 m por Gauss-Seidel
```

Os PPCs ficam na raiz, um diretório por programa (`PPC_01` a `PPC_04` e o PPC surpresa, `PPC_Surpresa_Gauss_Seidel_Placa`), e os próximos serão adicionados à medida que forem entregues. Cada PPC tem também a pasta `docs/`, com a Atividade para Casa (APC) correspondente resolvida e o esquema do problema que aparece no início do README interno (o PPC surpresa não teve APC).

Cada diretório de atividade ou PPC é isolado e contém o código-fonte, um `README.md` interno (problema, matemática, dicionário de variáveis, execução e validação) e a pasta `outputs/` com os resultados e figuras gerados. Os programas de `Extras/Fortran/` seguem a mesma estrutura e, quando leem dados, guardam os arquivos de entrada em `inputs/`. Os programas de `Extras/Python/` gravam as saídas em `outputs/` e estão documentados em [`Extras/Python/README.md`](Extras/Python/README.md).

### Programas para Casa (PPC)

| Pasta | Problema físico | Métodos | Resultado principal |
|---|---|---|---|
| [`PPC_01_Sedimentacao_Esfera_RK4`](PPC_01_Sedimentacao_Esfera_RK4) | Esfera caindo em fluido a baixo Reynolds (equação adimensionalizada, Stokes e Oseen) | Runge-Kutta de 4ª ordem | ordem observada 4,01; $`v^* = 0{,}632121`$ em $`t^* = St`$; instável para $`h/St \ge 3`$ |
| [`PPC_02_Bairstow_Fractal`](PPC_02_Bairstow_Fractal) | Polinômio característico de um sistema massa-mola-amortecedor | Bairstow (grau arbitrário) e fractal de Bairstow | $`\lambda = -2{,}151388 \pm 4{,}109186\,i`$ e $`-0{,}348612 \pm 1{,}834282\,i`$ |
| [`PPC_03_Conducao_Transiente_UO2`](PPC_03_Conducao_Transiente_UO2) | Condução transiente 1D em uma placa de combustível nuclear (UO₂) com geração interna | Diferenças finitas, Euler implícito e algoritmo de Thomas | permanente: 965,00 °C no centro e 340,00 °C na superfície; $`\tau_1 = 8{,}50`$ s |
| [`PPC_04_Aclive_Maximo_Barra`](PPC_04_Aclive_Maximo_Barra) | Potências de 20 aquecedores para aproximar um perfil de temperatura em uma barra | Aclive máximo com passo ótimo e algoritmo de Thomas | 133 iterações no caso base ($`\lambda = 0{,}02`$); 27 a 1203 conforme $`\lambda`$ |
| [`PPC_Surpresa_Gauss_Seidel_Placa`](PPC_Surpresa_Gauss_Seidel_Placa) | Condução de calor em uma placa 2D (equação de Laplace) | Gauss-Seidel (malha 2D e sistema genérico com relaxamento) | $`T_{centro} = 40{,}0000`$ °C; 56, 178 e 598 iterações ($`n = 5, 10, 20`$) |

### Atividades práticas

| Pasta | Problema físico | Métodos | Resultado principal |
|---|---|---|---|
| [`01_Bissecao_Falsa_Posicao`](Atividades_Praticas/01_Bissecao_Falsa_Posicao) | Profundidade da lâmina d'água em um canal aberto (equação de Manning) | Bisseção e falsa posição | $`H = 0{,}702293`$ m; 22 e 7 iterações |
| [`02_Newton_Secante`](Atividades_Praticas/02_Newton_Secante) | Temperatura de equilíbrio de uma superfície com convecção e radiação | Newton-Raphson e secante | $`T = 409{,}361573`$ K; 5 e 5 iterações |
| [`03_Newton_Sistemas_Tubulacoes`](Atividades_Praticas/03_Newton_Sistemas_Tubulacoes) | Divisão de vazão em dois ramos de tubulação em paralelo | Newton-Raphson para sistemas (regra de Cramer) | $`Q_1 = 0{,}034240`$ e $`Q_2 = 0{,}015760`$ m³/s; 4 iterações |
| [`04_Muller_Canal_Critico`](Atividades_Praticas/04_Muller_Canal_Critico) | Profundidade crítica em um canal trapezoidal (polinômio de sexta ordem) | Müller | $`H_c = 1{,}171045`$ m; 5 iterações; $`Fr^2 = 1{,}000000`$ |
| [`05_Eliminacao_Gaussiana`](Atividades_Praticas/05_Eliminacao_Gaussiana) | Rede de cinco reatores de mistura (05a) e estrutura de barras articuladas (05b) | Eliminação gaussiana ingênua e com pivoteamento parcial | $`c_3 = 19{,}0566`$ mg/m³, 115 FLOPs; barras quase paralelas são mal condicionadas |
| [`06_Inversao_Matricial_LU`](Atividades_Praticas/06_Inversao_Matricial_LU) | Flexibilidade de uma estrutura de cinco nós ligados por molas | Decomposição LU e inversão coluna a coluna | $`\lVert KC - I \rVert_{\max} = 6{,}7\times10^{-16}`$; $`u_2 = 106{,}838`$ mm |
| [`07_Otimizacao_Isolamento_Termico`](Atividades_Praticas/07_Otimizacao_Isolamento_Termico) | Espessura de isolante de custo mínimo em uma tubulação (energia perdida + isolante) | Razão áurea e interpolação quadrática | $`e^* = 72{,}06`$ mm; custo mínimo de R\$ 21 827,17; 28 e 8 avaliações de $`C`$ |

### Extras em Fortran

Programas extracurriculares, feitos por iniciativa própria (não são PPCs nem atividades da disciplina). A lista de rotinas de cada método está em [`Extras/Fortran/README.md`](Extras/Fortran/README.md).

| Pasta | Problema físico | Métodos | Resultado principal |
|---|---|---|---|
| [`01_Razao_Aurea_Isolamento`](Extras/Fortran/01_Razao_Aurea_Isolamento) | Espessura de isolante de custo mínimo (mesmo problema da Atividade 07) | Razão áurea | $`e^* = 72{,}06`$ mm e R\$ 21 827,17, idênticos ao Python |
| [`02_Gradiente_Conjugado_Molas`](Extras/Fortran/02_Gradiente_Conjugado_Molas) | Equilíbrio de três molas como mínimo da energia potencial | Aclive máximo e gradiente conjugado | 3 iterações no conjugado contra 229 no aclive |
| [`03_Simplex_Producao`](Extras/Fortran/03_Simplex_Producao) | Plano de produção de lucro máximo de uma refinaria | SIMPLEX (tableau) | $`Z = 1413{,}89`$ em $`(4{,}889;\ 3{,}889)`$ t, em 3 iterações |
| [`04_Regressao_Minimos_Quadrados`](Extras/Fortran/04_Regressao_Minimos_Quadrados) | Ensaio térmico de um transformador e resfriamento de um motor | Mínimos quadrados (reta e exponencial linearizada) | $`hA = 29{,}9268`$ W/K; $`k = 0{,}059855`$ 1/min |
| [`05_Interpolacao_Newton_Spline`](Extras/Fortran/05_Interpolacao_Newton_Spline) | Estimar $`\ln 2`$ por uma tabela; curva suave por quatro pontos | Newton e spline cúbica natural | $`p_3(2) = 0{,}62877`$; $`s(5) = 1{,}10289`$ |
| [`06_Integracao_Trapezio_Simpson`](Extras/Fortran/06_Integracao_Trapezio_Simpson) | Energia gerada por um painel solar num dia | Trapézio e Simpson 1/3 | ordens observadas 2 e 4; $`E = 2296{,}47`$ Wh |
| [`07_Euler_RK4_Resfriamento`](Extras/Fortran/07_Euler_RK4_Resfriamento) | Resfriamento de Newton com solução exata | Euler e RK4 | ordens observadas 1,01 e 4,06 |
| [`08_RK4_Sistema_Massa_Mola`](Extras/Fortran/08_RK4_Sistema_Massa_Mola) | Oscilador massa-mola-amortecedor | RK4 para sistemas de EDOs | ordem observada 3,98 |
| [`09_Liebmann_Placa_Laplace`](Extras/Fortran/09_Liebmann_Placa_Laplace) | Temperatura numa placa com borda fria ou isolada | Liebmann com sobre-relaxação | 72 varreduras com $`\lambda^* = 1{,}73`$ contra 563 com $`\lambda = 1`$ |
| [`10_Resfriamento_Transformador`](Extras/Fortran/10_Resfriamento_Transformador) | Transformador desligado: ensaio, resfriamento e energia | Regressão + RK4 + trapézio e Simpson | Simpson a 0,1 J do balanço de energia (2,86 MJ) |

### Extras em Python

Programas de estudo em Python, também extracurriculares. A documentação de cada um está em [`Extras/Python/README.md`](Extras/Python/README.md).

| Programa | Problema | Métodos | Resultado principal |
|---|---|---|---|
| [`bomba_centrifuga`](Extras/Python/bomba_centrifuga) | Seleção e operação de uma bomba centrífuga em uma instalação | Eliminação gaussiana com pivoteamento, razão áurea, falsa posição, Bairstow, Newton-Raphson, secante e interpolação quadrática | $`Q_{op} = 50{,}709`$ m³/h; $`Q_{BEP} = 43{,}948`$ m³/h; faixa de 27,94 a 57,27 m³/h |
| [`bairstow_generico.py`](Extras/Python/bairstow_generico.py) | Fatores quadráticos de $`x^5 - 1`$ | Bairstow e fractal de Bairstow | bacias de convergência dos fatores $`(r, s) = (-1{,}618;\ -1)`$ e $`(0{,}618;\ -1)`$ |
| [`razao_aurea_interpolacao_quadratica.py`](Extras/Python/razao_aurea_interpolacao_quadratica.py) | Mínimo de parábolas de teste | Razão áurea e interpolação quadrática | mínimo em $`x = 2`$ pelos dois métodos |
| [`placa_retangular_gauss_seidel.py`](Extras/Python/placa_retangular_gauss_seidel.py) | Placa 2 m x 1 m com bordas a 100, 50, 0 e 0 °C | Gauss-Seidel na malha | $`T(1;\ 0{,}5) = 27{,}76`$ °C com $`h = 0{,}0625`$ m (exata: 27,74 °C) |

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
| Gauss-Seidel em malha 2D (Laplace) | `PPC_Surpresa_Gauss_Seidel_Placa/gauss_seidel.py` | `gauss_seidel_malha_2d(temperaturas_iniciais, tolerancia, max_iteracoes)` | malha quadrada com contorno e chute inicial |
| Gauss-Seidel para $`Ax = b`$ (com relaxamento) | `PPC_Surpresa_Gauss_Seidel_Placa/gauss_seidel.py` | `gauss_seidel_sistema(matriz_A, vetor_b, tolerancia, max_iteracoes, relaxamento)` | matriz sem zeros na diagonal (convergência garantida se diagonalmente dominante) |
| Runge-Kutta de 4ª ordem (um passo) | `PPC_01_Sedimentacao_Esfera_RK4/metodo_runge_kutta.py` | `passo_rk4(funcao, tempo, valor, passo)` | $`dv/dt = f(t, v)`$ e passo |
| Runge-Kutta de 4ª ordem (trajetória) | `PPC_01_Sedimentacao_Esfera_RK4/metodo_runge_kutta.py` | `integrar_rk4(funcao, valor_inicial, tempo_inicial, tempo_final, passo)` | EDO de 1ª ordem com valor inicial |
| Bairstow (todas as raízes de um polinômio) | `PPC_02_Bairstow_Fractal/metodo_bairstow.py` | `bairstow(coeficientes, r0, s0, tolerancia, max_iteracoes)` | coeficientes reais e chute $`(r_0, s_0)`$ |
| Fractal de Bairstow | `PPC_02_Bairstow_Fractal/fractal_bairstow.py` | `varrer_plano(coeficientes, limite_r, limite_s, resolucao, tolerancia, max_iteracoes)` | polinômio e janela no plano $`(r_0, s_0)`$ |
| Algoritmo de Thomas (fatoração LU tridiagonal) | `PPC_03_Conducao_Transiente_UO2/algoritmo_thomas.py` | `thomas_fatorar(e, f, g)` e `thomas_resolver(e_lu, f_lu, g, r)` | matriz tridiagonal; a fatoração é feita uma vez e reutilizada |
| Aclive máximo (gradiente descendente com passo ótimo) | `PPC_04_Aclive_Maximo_Barra/gradiente_descendente.py` | `gradiente_descendente(sistema, peso_lambda)` | função quadrática com sistema tridiagonal pronto (`modelo_termico.py`) |
| Razão áurea (minimização 1D) | `Atividades_Praticas/07_Otimizacao_Isolamento_Termico/metodos_otimizacao.py` | `razao_aurea(funcao, limite_inferior, limite_superior, tolerancia, max_iteracoes)` | intervalo que contém um único mínimo |
| Interpolação quadrática (minimização 1D) | `Atividades_Praticas/07_Otimizacao_Isolamento_Termico/metodos_otimizacao.py` | `interpolacao_quadratica(funcao, x1, x2, x3, tolerancia, max_iteracoes, parar_pelo_vertice)` | três pontos com $`f(x_2) < f(x_1)`$ e $`f(x_2) < f(x_3)`$ |

Todos os métodos são genéricos (servem para qualquer $`f(x)`$ ou qualquer sistema do tamanho indicado) e devolvem a aproximação final e, conforme o método, o histórico de iterações e um indicador de convergência.

## Como executar

Requisitos:

- **Python 3** (testado com Python 3.13). Os métodos e as simulações usam apenas a biblioteca padrão (`math`, `cmath`, `os`, `random`); os vetores e matrizes são listas Python.
- **matplotlib**, somente para os scripts `graficos.py` que geram as figuras (`pip install matplotlib`).
- `numpy` só é usado em dois programas de `Extras/Python/` (`bairstow_generico.py` e `placa_retangular_gauss_seidel.py`), para guardar as malhas (`pip install numpy`).
- **gfortran** (ou outro compilador Fortran 90), só para os programas de `Extras/Fortran/`, que não usam nenhuma biblioteca externa.

Cada atividade e cada PPC são executados de dentro da sua pasta (ou da raiz, informando o caminho):

```bash
cd Atividades_Praticas/01_Bissecao_Falsa_Posicao
python main.py        # simulação e relatório em outputs/resultados.txt
python graficos.py    # figuras em outputs/
```

Os programas em Fortran também são compilados e executados de dentro da sua pasta:

```bash
cd Extras/Fortran/07_Euler_RK4_Resfriamento
gfortran -Wall rk4_resfriamento.f90 -o rk4_resfriamento
./rk4_resfriamento    # Windows (PowerShell): .\rk4_resfriamento.exe
python graficos.py    # figuras em outputs/
```

Os programas em Python de `Extras/Python/` rodam do mesmo jeito (`python main.py` dentro de `bomba_centrifuga/`, ou `python <arquivo>.py` dentro de `Extras/Python/`).

As instruções detalhadas de cada programa estão no `README.md` da respectiva pasta. Nos PPCs, as saídas (`outputs/`) e a Atividade para Casa resolvida (`docs/`) ficam na própria pasta do PPC.

## Convenções de código


- Somente funcionalidades matemáticas básicas e gráficos (`matplotlib`); nenhuma função pronta que resolva diretamente o problema numérico.
- Nomes de variáveis autoexplicativos, código comentado e sem variáveis não utilizadas.
- Sem repetição de lógica: o problema físico fica em um módulo próprio e os métodos em outro, de modo que o mesmo problema é resolvido por métodos diferentes sem duplicar código.
- Cada método é uma função genérica, separada do problema, e todos os resultados são verificados contra uma referência (solução analítica, dados do enunciado ou outro método) na seção de validação do README de cada pasta.
- Nos programas em Fortran: `implicit none` em todos, reais em dupla precisão (`real*8`, com literais `d0`), constantes como `parameter` e caminhos `inputs/` e `outputs/` relativos à pasta do programa.

## Bibliografia geral

Referências que fundamentam a disciplina como um todo, no formato da ABNT (NBR 6023). As referências usadas só em um programa estão na seção "Bibliografia específica" do README de cada pasta.

- CHAPMAN, Stephen J. *Fortran 95/2003 for scientists and engineers*. 3. ed. Boston: McGraw-Hill, 2008. (Linguagem Fortran dos programas de `Extras/Fortran/`.)
- CHAPRA, Steven C.; CANALE, Raymond P. *Métodos numéricos para engenharia*. 5. ed. São Paulo: McGraw-Hill, 2008. (Livro-texto: todos os métodos do repositório.)
- FREE SOFTWARE FOUNDATION. *Using GNU Fortran*. Disponível em: <https://gcc.gnu.org/onlinedocs/gfortran/>. Acesso em: 10 dez. 2026. (Compilador `gfortran`.)
- GONTIJO, Rafael Gabler. *Notas de aula do curso de Cálculo Numérico Aplicado*. Brasília: Universidade de Brasília, 2026. (Conteúdo e notação da disciplina.)
- HUNTER, John D. Matplotlib: a 2D graphics environment. *Computing in Science & Engineering*, v. 9, n. 3, p. 90-95, 2007. (Biblioteca dos gráficos.)
- INCROPERA, Frank P. et al. *Fundamentos de transferência de calor e de massa*. 6. ed. Rio de Janeiro: LTC, 2008. (Modelos térmicos de várias atividades e PPCs.)
- UNIVERSIDADE DE BRASÍLIA. Departamento de Engenharia Mecânica. *Manual de boas práticas: Cálculo Numérico Aplicado*. Brasília: UnB, 2026. (Organização deste repositório e padrão dos códigos.)
