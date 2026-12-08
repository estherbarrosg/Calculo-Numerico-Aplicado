# Extras

Códigos feitos por iniciativa própria, **além do que o Plano de Ensino exige** (extracurriculares). Não fazem parte de nenhuma atividade prática nem de nenhum PPC e **não seguem a estrutura padrão** das demais pastas (módulos separados, `main.py`, `outputs/` e README interno). Ficam aqui, na versão original, como registro de estudo.

| Arquivo | O que é |
|---|---|
| `BairstowGenerico.py` | Método de Bairstow para raízes de polinômios e fractal de Bairstow do polinômio $`x^5 - 1`$. A versão organizada do método, com validação e fractal, está em [`PPC_02_Bairstow_Fractal`](../PPC_02_Bairstow_Fractal). |
| `PlacaRetangularGaussSeidel.py` | Gauss-Seidel na malha 2D, sem montar matriz, para a equação de Laplace em uma placa retangular de 2 m × 1 m (esquerda a 100 °C, topo a 50 °C, base e direita a 0 °C), com $`h`$ = 0,25; 0,125 e 0,0625 m, resíduo máximo e temperatura no ponto (1,0 m; 0,5 m). A versão organizada da atividade de Gauss-Seidel está em [`Atividades_Praticas/07_Gauss_Seidel_Placa`](../Atividades_Praticas/07_Gauss_Seidel_Placa). |
| `bomba_centrifuga_corrigido.py` | Código original da autora, mantido sem alterações. |
| `GENERICO_RazaoAureaInterpolacaoQuadratica.py` | Código original da autora, mantido sem alterações. Tema relacionado: [`Atividades_Praticas/08_Otimizacao_Isolamento_Termico`](../Atividades_Praticas/08_Otimizacao_Isolamento_Termico) (razão áurea e interpolação quadrática organizadas). |

## Observações

- `PlacaRetangularGaussSeidel.py` usa `numpy` (`pip install numpy`) para guardar a malha e grava os arquivos `temperaturas_h*.txt` na pasta de onde o script é executado. Para rodar: `python PlacaRetangularGaussSeidel.py`.
- Os arquivos desta pasta não foram padronizados segundo o Manual de Boas Práticas.
