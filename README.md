# Fusível Automotivo

Simulação termoelétrica fracamente acoplada de um fusível automotivo (ATOF laranja de 40A, estanho) com FEniCSx. Trabalho Computacional 6 de Modelagem e Simulação Multifísica (UFMG).

O problema combina duas físicas:

1. Elétrica: equação de continuidade da corrente, `div(sigma grad(phi)) = 0`, que fornece o potencial e a densidade de corrente no condutor.
2. Térmica: equação do calor transiente com fonte Joule `f = sigma |grad(phi)|^2`, convecção na fronteira e Euler implícito no tempo.

No caso acoplado a resistividade varia com a temperatura, `rho(T) = rho0 [1 + alpha (T - T0)]`, e a fonte Joule é reavaliada ao longo da simulação. Os resultados são comparados com as curvas tempo-corrente do datasheet e com a temperatura de fusão do estanho (~505 K).

## Estrutura

```
fusivel-automotivo/
├── README.md
├── environment.yml          # ambiente conda (tc6)
├── fusivel.py               # geometria, malha, problema elétrico, térmico, acoplamento e gráficos
├── referencias/             # enunciado, datasheet, etc
├── resultados/              # saídas geradas (msh, png, etc)
```

## Dimensões do fusível

Valores do datasheet (Littelfuse ATOF) e do arquivo `geometria_fusivel.txt`. Medidas em mm.

| Item | Valor |
|---|---|
| Largura total x altura total | 19,1 x 18,8 |
| Distância externa entre terminais | 14,5 |
| Largura de cada terminal | 5,2 |
| Parte exposta dos terminais | 6,5 |
| Espessura fora do plano | 0,65 |
| Furo central em cada terminal | 1,25 x 1,6 |
| Filamento (serpentina) | 3 retas (4,35 / 3,20 / 4,35), 2 curvas de 180°, raio externo 1,15 |
| Largura do filamento | 0,70 nas retas 1 e 3, 0,50 na reta 2 |
| Corrente nominal | 40 A (fusível laranja) |

## Propriedades e parâmetros

| Grandeza | Valor | Fonte |
|---|---|---|
| Resistividade a 0 °C | 115 nΩ·m | Wikipedia, Tin |
| Coeficiente de temperatura (alfa) | 4,2e-3 K⁻¹ | Tabelas de coeficientes de resistência (valores de 4,2e-3 a 4,7e-3) |
| Condutividade térmica | 66,8 W/(m·K) | Wikipedia, Tin |
| Densidade | 7310 kg/m³ | WebElements, Tin |
| Calor específico | 228,4 J/(kg·K) | Calculado a partir do calor molar |
| Temperatura de fusão | 505,08 K | Wikipedia, Tin |
| Coef. de convecção (h) | 10 W/(m²·K) | Faixa de 2 a 25 para convecção natural em gases (Incropera, Fundamentals of Heat and Mass Transfer) |
| Temperatura ambiente | 298,15 K (25 °C) | Enunciado |

Hipóteses: modelo 2D planar com perda pelas faces `2h/e (T - T∞)`, convecção nas bordas laterais e bases dos terminais mantidas a T∞ (sumidouro de calor).

## Parâmetros ajustáveis

No início de `fusivel.py`: `corrente_nominal`, `coef_conveccao`, `tolerancia_sigma`, `multiplos_corrente`, `passo_tempo_ref` e `tempo_maximo`.

## Pré-requisitos

- Miniforge (conda com canal conda-forge por padrão)
- Linux ou macOS: instalação nativa
- Windows: o FEniCSx não tem build nativo no conda-forge, então usar WSL2 (Ubuntu) com Miniforge dentro do WSL, ou Docker

## Configuração do ambiente

### 1. Instalar o Miniforge (se ainda não tiver)

Baixe o instalador em https://github.com/conda-forge/miniforge e rode:

```bash
bash Miniforge3-$(uname)-$(uname -m).sh
```

Se já estiver instalado numa pasta própria (ex.: `~/Downloads/miniforge3`), basta inicializar o shell:

```bash
~/Downloads/miniforge3/bin/conda init bash   # ou zsh
```

### 2. Criar o ambiente

Na raiz do repositório:

```bash
conda env create -f environment.yml
conda activate tc6
```
Se o solver demorar, use `mamba env create -f environment.yml`.

### 3. Testar

```bash
python -c "import dolfinx, gmsh, ufl; from mpi4py import MPI; from petsc4py import PETSc; print(dolfinx.__version__, PETSc.ScalarType)"
```

Deve imprimir a versão do dolfinx e `<class 'numpy.float64'>` (PETSc real).

### 4. Atualizar o ambiente

Se alguém adicionar pacote ao `environment.yml`:

```bash
conda env update -f environment.yml --prune
```

## Executando

```bash
conda activate tc6
python fusivel.py
```

Os resultados são salvos em `resultados/` e podem ser abertos no Gmsh. Rode:
```bash
# Malha com os campos:
gmsh resultados/malha.msh resultados/campos.pos 
```

E depois:

```bash
# Malha e simulação de temperatura:
gmsh resultados/malha.msh resultados/temperatura.pos

# Quando abrir no Gmsh, clique no botão de play, no canto inferior esquerdo
# A animação irá rodar
```

## Saídas

| Arquivo | Conteúdo |
|---|---|
| malha.msh, malha.png | Malha |
| potencial.png, fonte_joule.png, campos.pos | Potencial elétrico e fonte Joule |
| temperatura.png, temperatura.pos | Temperatura máxima no tempo e animação (a 40 A) |
| tempo_fusao.csv, tempo_corrente.png | Tempo até a fusão × corrente, com as janelas do datasheet |

## Etapas do trabalho

1. Pesquisar propriedades do estanho (resistividade, alpha, condutividade térmica, densidade, calor específico, temperatura de fusão) e definir h de convecção, citando fontes.
2. Construir a geometria 2D (gmsh) a partir de `geometria_fusivel.txt` e gerar a malha com refinamento no filamento.
3. Resolver o problema elétrico (Neumann com corrente no terminal esquerdo, Dirichlet `phi = 0` no direito) e conferir corrente de entrada igual à de saída.
4. Calcular a fonte Joule e resolver o problema térmico transiente (Euler implícito, convecção na fronteira), caso desacoplado.
5. Implementar o caso acoplado com `sigma(T)` e um critério de reavaliação de `f` justificado (por exemplo, variação relativa de `sigma` acima de uma tolerância). Tolerância adotada: 2% (estudo de 0% a 10%).
6. Varrer correntes de 100% a 600% da nominal (40 A), medir o tempo até T atingir a fusão e comparar com a curva tempo-corrente do datasheet.
7. Gerar figuras (malha, potencial, densidade de corrente, temperatura, curva tempo x corrente).
8. Escrever o relatório (formas fracas, condições de contorno, geometria, análise) e exportar em PDF para o Moodle.
