# MAC034 — Projeto Colaborativo Abaqus e Python (Entrega Final — Etapa 4)

**Tema 4:** Trocador de Calor com Furos (Referência-base: Sun et al., 2025)  
**Equipe:** Caio Augusto, Felipe Gotelip, Felipe Sachetto e Mickaell Oliveira  
**Disciplina:** MAC034 — Métodos Computacionais Aplicados à Engenharia (UFJF, 2026)

---

## 1. Estrutura dos Arquivos

```text
etapa4/
├── README.md                                      # Este guia de reprodução
├── requirements.txt                               # Bibliotecas Python necessárias
├── relatorio/
│   └── relatorio_final_MAC034.pdf                 # Relatório técnico consolidado (7 páginas, padrão SBC)
├── modelos_abaqus/
│   ├── etapa1_modelo_base.cae                     # Modelo-base original no Abaqus/CAE (Etapa 1)
│   ├── etapa2_modelo_base_D1p2.inp                # Arquivo .inp de referência (D = 1,2 mm)
│   ├── etapa3_modelo_inicial_D1p0_P2p0.inp        # Arquivo .inp inicial (D = 1,0 mm; P = 2,0 mm)
│   └── etapa3_modelo_otimizado.inp                # Arquivo .inp ótimo (D* = 1,0259 mm; P* = 1,8259 mm)
├── scripts/
│   ├── etapa2/
│   │   ├── src/
│   │   │   ├── parametrizar.py                    # Gerador paramétrico de malha DC2D4 e .inp (Etapa 2)
│   │   │   ├── extrair_odb.py                     # Extrator de NT11, HFL e RFL11 do .odb (abaqus python)
│   │   │   └── run_pipeline.py                    # Orquestrador automatizado e validação (Etapa 2)
│   │   ├── modelos/modelo_base.inp                # Referência legada usada na validação da Etapa 2
│   │   └── referencias/                           # Dados da execução independente de referência (D = 1,2 mm)
│   └── etapa3/
│       └── src/
│           ├── parametrizar.py                    # Gerador paramétrico em (D, P) e .inp (Etapa 3)
│           ├── extrair_odb.py                     # Extrator de .odb via abaqus python
│           └── otimizar.py                        # Estudo paramétrico 5x5 + otimização Nelder-Mead/COBYLA
└── resultados/
    ├── etapa2/                                    # CSV, XLSX, JSON de manifesto e gráfico da Etapa 2
    └── etapa3/                                    # CSVs, XLSX, JSON de resumo e 3 painéis gráficos da Etapa 3
```

---

## 2. Softwares e Dependências

- **Abaqus:** Abaqus/Standard Learning Edition 2026 (compatível com versões recentes do SIMULIA Abaqus; limite de 1000 nós atendido pela malha de 917 nós e 800 elementos `DC2D4`).
- **Python:** Python 3.9+ (testado com Python 3.13.1).
- **Bibliotecas Python** (`requirements.txt`):
  - `numpy >= 1.24.0`
  - `scipy >= 1.10.0`
  - `pandas >= 2.0.0`
  - `openpyxl >= 3.1.0`
  - `matplotlib >= 3.8.0`

Instalação das dependências a partir da raiz de `etapa4/`:

```powershell
python -m pip install -r requirements.txt
```

---

## 3. Como Reproduzir as Simulações

### 3.1 Automação e Validação da Etapa 2

Entre na pasta `scripts/etapa2/` e execute o pipeline (por padrão roda `D = 0,6; 1,0; 1,2 mm` com `T_cold = 573 K` e `T_hot = 1073 K`):

```powershell
cd scripts/etapa2
python src/run_pipeline.py
```

Se `abaqus.bat` não estiver no `PATH` do sistema, informe o caminho explicitamente:

```powershell
python src/run_pipeline.py --abaqus "C:\Program Files\SIMULIA\Commands\abaqus.bat"
```

### 3.2 Estudo Paramétrico e Otimização da Etapa 3

Entre na pasta `scripts/etapa3/` e execute o otimizador (executa as 25 simulações do estudo paramétrico $5 \times 5$ e a otimização Nelder-Mead + COBYLA diretamente no Abaqus):

```powershell
cd scripts/etapa3
python src/otimizar.py
```

Caso queira especificar o caminho do Abaqus ou salvar as saídas em outro diretório:

```powershell
python src/otimizar.py --abaqus "C:\Program Files\SIMULIA\Commands\abaqus.bat" --resultados-dir ./meus_resultados
```

As simulações temporárias (`.inp`, `.odb`, `.sta`, logs) são isoladas automaticamente na pasta temporária do sistema (`%TEMP%`), evitando misturar arquivos entre execuções.

---

## 4. Como Modificar os Parâmetros

### Via linha de comando (sem editar código)
- **Etapa 2 (`run_pipeline.py`)**: aceita `--diametros`, `--t-cold`, `--t-hot`, `--fator-k`, `--sim-dir` e `--resultados-dir`. Exemplo:
  ```powershell
  python src/run_pipeline.py --diametros 0.8 1.0 1.2 --t-cold 600 --t-hot 1050 --fator-k 1.0
  ```
- **Etapa 3 (`otimizar.py`)**: aceita `--t-cold`, `--t-hot`, `--fator-k`, `--sim-dir`, `--resultados-dir` e `--modelos-dir`.

### No código-fonte (para alterar limites, grade ou restrições da Etapa 3)
Em `scripts/etapa3/src/otimizar.py`:
- **Limites das variáveis de projeto**: `D_MIN`, `D_MAX`, `P_MIN`, `P_MAX` e ponto inicial `X0_INICIAL`.
- **Grade do estudo paramétrico**: tuplas `GRADE_D` e `GRADE_P`.
- **Restrições do problema**: `T_PAREDE_MIN` (0,80 mm), `HFL_MAX_ADM` (16,00 W/mm²) e `Q_LINHA_MIN` (60,00 kW/m).
- **Densidade de malha**: em `scripts/etapa3/src/parametrizar.py`, ajustar `SETORES` (40) e `CAMADAS` (5), mantendo o total de nós abaixo de 1000 caso utilize a Learning Edition.
