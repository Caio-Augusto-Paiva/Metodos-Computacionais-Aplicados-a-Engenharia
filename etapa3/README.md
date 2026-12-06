# MAC034 — Etapa 3: Estudo Paramétrico e Otimização da Célula Térmica

Esta pasta contém os scripts, modelos, tabelas e gráficos da **Etapa 3 (Otimizar)** do projeto colaborativo do trocador de calor compacto com furos em Haynes 282, baseado em Sun et al. (2025). Todas as simulações foram executadas automaticamente no **Abaqus/Standard Learning Edition 2026** com extração dos arquivos `.odb` via `abaqus python`.

## 1. Formulação Matemática da Otimização

Mantendo o arranjo alternado de quatro furos (dois quentes a $T_H = 1073\text{ K}$ e dois frios a $T_C = 573\text{ K}$) e a condutividade dependente da temperatura $k(T)$ do Haynes 282, a geometria da célula unitária quadrada ($L = 2P$) é controlada por duas variáveis de projeto:

- **Diâmetro dos canais**: $D \in [0{,}60;\, 1{,}40]\text{ mm}$
- **Passo entre centros de furos vizinhos**: $P \in [1{,}80;\, 2{,}20]\text{ mm}$

A espessura mínima de parede entre furos vizinhos é $t = P - D$, e a massa de sólido por unidade de profundidade é $m'(D, P) = \rho (4P^2 - \pi D^2)$, com $\rho = 8{,}2\text{ g/cm}^3$.

### Função Objetivo
Conforme discutido nas Seções 4.3, 4.4 e 6.3 do relatório das Etapas 1 e 2, busca-se maximizar a **taxa de transferência de calor por unidade de massa sólida** (calor específico geométrico da célula):

$$\max_{D, P}\; J(D, P) = \frac{q'(D, P)}{m'(D, P) / 1000} \quad [\text{kW/kg}]$$

### Restrições Físicas e de Projeto
Para evitar paredes excessivamente finas (pressão de $25\text{ MPa}$ nos canais frios) e picos excessivos de fluxo térmico nas pontes entre canais, impõem-se três restrições de desigualdade ($g_j \le 0$):

1. **Espessura mínima de parede**:
   $$g_1(D, P) = 0{,}80 - (P - D) \le 0 \quad (t \ge 0{,}80\text{ mm})$$
2. **Limite de concentração de fluxo de calor**:
   $$g_2(D, P) = \text{HFL}_{\max}(D, P) - 16{,}00 \le 0 \quad (\text{HFL}_{\max} \le 16{,}00\text{ W/mm}^2)$$
3. **Desempenho térmico mínimo por célula**:
   $$g_3(D, P) = 60{,}00 - q'(D, P) \le 0 \quad (q' \ge 60{,}00\text{ kW/m})$$

### Função Penalizada
Na primeira fase da otimização, utiliza-se penalidade exterior quadrática para transformar o problema restrito em minimização irrestrita:

$$\Phi(D, P) = -J(D, P) + w_1 \max(0, g_1)^2 + w_2 \max(0, g_2)^2 + w_3 \max(0, g_3)^2$$

com $w_1 = 50000$, $w_2 = 10000$ e $w_3 = 1000$.

## 2. Método de Otimização Integrado ao Abaqus

O script `src/otimizar.py` integra automaticamente a geração da malha estruturada `DC2D4` (917 nós e 800 elementos, `src/parametrizar.py`), a submissão e verificação de cada job no Abaqus/Standard, a leitura dos campos `NT11`, `HFL` e `RFL11` no `.odb` (`src/extrair_odb.py`) e a busca numérica em duas etapas (totalizando **101 jobs únicos** executados no Abaqus):

1. **Estudo paramétrico fatorial completo ($5 \times 5 = 25$ simulações)**: varredura de $D \in \{0{,}60;\, 0{,}80;\, 1{,}00;\, 1{,}20;\, 1{,}40\}\text{ mm}$ e $P \in \{1{,}80;\, 1{,}90;\, 2{,}00;\, 2{,}10;\, 2{,}20\}\text{ mm}$.
2. **Otimização iterativa (119 avaliações registradas com cache)**:
   - **Busca direta Nelder-Mead** sobre $\Phi(D, P)$ partindo do modelo inicial $\mathbf{x}_0 = (1{,}00;\, 2{,}00)\text{ mm}$;
   - **Refinamento restrito COBYLA** com imposição explícita das restrições $g_1, g_2, g_3$ e limites de caixa, convergindo exatamente para a interseção das fronteiras ativas.

## 3. Resultados e Comparação Quantitativa

Entre os 25 pontos do estudo paramétrico, apenas 3 combinações atendem simultaneamente às três restrições: $(1{,}20;\, 2{,}00)$, $(1{,}20;\, 2{,}10)$ e $(1{,}40;\, 2{,}20)\text{ mm}$, com máximo discreto de $J = 711{,}99\text{ kW/kg}$ em $D=1{,}20\text{ mm}, P=2{,}00\text{ mm}$.

Com a otimização contínua em $(D, P)$, o algoritmo reduz o passo $P$ e ajusta $D$ até atingir simultaneamente as duas restrições ativas ($t = 0{,}8000\text{ mm}$ e $\text{HFL}_{\max} = 16{,}00\text{ W/mm}^2$), encontrando o ótimo em:

- **$D^* = 1{,}0259\text{ mm}$**
- **$P^* = 1{,}8259\text{ mm}$** ($L_{\text{célula}} = 3{,}6518\text{ mm}$, $t^* = 0{,}8000\text{ mm}$)

| Cenário | $D$ (mm) | $P$ (mm) | $t$ (mm) | Massa $m'$ (g/m) | $q'$ (kW/m) | $\text{HFL}_{\max}$ (W/mm²) | $J = q'/m'$ (kW/kg) | Custo [USD/(kW/m)] | Ganho em $J$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Modelo Inicial** (Sun et al., 2025) | 1,0000 | 2,0000 | 1,0000 | 105,44 | 53,41 | 13,28 | 506,55 | 0,1678 | — |
| **Otimizado 1D** ($P = 2{,}00\text{ mm}$ fixo) | 1,2000 | 2,0000 | 0,8000 | 94,10 | 67,00 | 15,68 | 711,99 | 0,1194 | +40,56% |
| **Otimizado 2D** ($D$ e $P$ livres) | **1,0259** | **1,8259** | **0,8000** | **82,24** | **61,23** | **16,00** | **744,51** | **0,1142** | **+46,98%** |

Em relação ao modelo inicial, a solução otimizada 2D aumenta o calor transferido por unidade de massa ($J$) em **46,98%**, eleva $q'$ em **14,64%**, reduz a massa de sólido por metro em **22,00%** e reduz o custo de matéria-prima por $\text{kW/m}$ transferido em **31,96%**, com desbalanço energético no Abaqus de **0,000188%**.

## 4. Estrutura dos Arquivos

- `src/parametrizar.py`: geração paramétrica da malha `DC2D4` e arquivo `.inp` para $(D, P)$.
- `src/extrair_odb.py`: rotina de extração de `.odb` via `abaqus python`.
- `src/otimizar.py`: orquestrador completo do estudo paramétrico, otimização no Abaqus e exportação.
- `modelos/modelo_inicial_D1p0_P2p0.inp` e `modelos/modelo_otimizado.inp`: arquivos de entrada do Abaqus para os modelos inicial e ótimo.
- `resultados/estudo_parametrico.csv`: tabela das 25 simulações.
- `resultados/historico_otimizacao.csv`: registro de todas as 119 avaliações do otimizador.
- `resultados/comparacao_solucoes.csv`: comparação quantitativa entre modelo inicial, ótimo 1D e ótimo 2D.
- `resultados/resultados_etapa3.xlsx`: planilha consolidada com 4 abas.
- `resultados/estudo_parametrico.png`, `evolucao_otimizacao.png`, `comparacao_inicial_vs_otimizado.png`: gráficos de análise e convergência.
- `resultados/resumo_otimizacao.json`: resumo estruturado da execução.

## 5. Como Executar

Requer **Abaqus 2026 Learning Edition** (ou versão compatível) e Python 3.9+ com as bibliotecas de `requirements.txt`. Na pasta `etapa3/`:

```powershell
python -m pip install -r requirements.txt
python src/otimizar.py
```

O script detecta `abaqus` no `PATH` ou nos caminhos padrão do Windows. Para informar outro caminho:

```powershell
python src/otimizar.py --abaqus "C:\Program Files\SIMULIA\Commands\abaqus.bat"
```
