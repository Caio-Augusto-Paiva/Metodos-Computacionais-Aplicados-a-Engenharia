"""Gera a célula térmica 2D do trocador com quatro furos.

As coordenadas e as propriedades seguem a Etapa 1: célula 4 x 4 mm,
furos alternados quentes/frios, Haynes 282, espessura de 1 mm e
condução permanente. A malha estruturada é recriada para cada D.
"""

from math import cos, isfinite, pi, sin
from pathlib import Path


# Tabela k(T) exportada do modelo Abaqus da Etapa 1, em W/(mm K).
CONDUTIVIDADE = (
    (473, 0.0143011), (523, 0.0154198), (573, 0.0165118),
    (623, 0.0175771), (673, 0.0186158), (723, 0.0196278),
    (773, 0.0206131), (823, 0.0215717), (873, 0.0225037),
    (923, 0.0234089), (973, 0.0242875), (1023, 0.0251395),
    (1073, 0.0259647), (1123, 0.0267633), (1173, 0.0275352),
)
CENTROS = ((1.0, 1.0, "hot"), (3.0, 1.0, "cold"),
           (1.0, 3.0, "cold"), (3.0, 3.0, "hot"))
SETORES = 40
CAMADAS = 5


def _numero(valor):
    """Representa números decimais válidos no arquivo de entrada do Abaqus."""
    return format(valor, ".12g")


def _linhas_set(nome, rotulos):
    linhas = ["*Nset, nset=%s" % nome]
    for inicio in range(0, len(rotulos), 16):
        linhas.append(", ".join(str(n) for n in rotulos[inicio:inicio + 16]))
    return linhas


def gerar_inp(destino_path, params):
    """Cria uma malha DC2D4 e um job térmico para um diâmetro D em mm.

    O limite de 917 nós permite usar o Abaqus Learning Edition (1000 nós).
    """
    destino_path = Path(destino_path)
    diametro = float(params["D"])
    t_cold = float(params["T_cold"])
    t_hot = float(params["T_hot"])
    fator_k = float(params.get("fator_k", 1.0))

    if not all(isfinite(v) for v in (diametro, t_cold, t_hot, fator_k)):
        raise ValueError("Todos os parâmetros devem ser finitos.")
    if not 0.6 <= diametro <= 1.4:
        raise ValueError("D deve ficar entre 0,6 e 1,4 mm (Etapa 1).")
    if not 473 <= t_cold < t_hot <= 1173:
        raise ValueError("Exige-se 473 <= T_cold < T_hot <= 1173 K, faixa de k(T).")
    if fator_k <= 0:
        raise ValueError("fator_k deve ser positivo.")

    raio = diametro / 2.0
    nos = []
    elementos = []
    indice_no = {}
    paredes = {"hot": [], "cold": []}

    def adicionar_no(x, y):
        # A borda quadrada é compartilhada pelas quatro submalhas.
        chave = (round(x, 10), round(y, 10))
        if chave not in indice_no:
            indice_no[chave] = len(nos) + 1
            nos.append((x, y))
        return indice_no[chave]

    for cx, cy, lado in CENTROS:
        aneis = []
        for camada in range(CAMADAS + 1):
            frac = float(camada) / CAMADAS
            anel = []
            for setor in range(SETORES):
                angulo = 2.0 * pi * setor / SETORES
                c, s = cos(angulo), sin(angulo)
                raio_quadrado = 1.0 / max(abs(c), abs(s))
                distancia = raio + frac * (raio_quadrado - raio)
                anel.append(adicionar_no(cx + distancia * c,
                                        cy + distancia * s))
            aneis.append(anel)

        paredes[lado].extend(aneis[0])
        for camada in range(CAMADAS):
            interno, externo = aneis[camada], aneis[camada + 1]
            for setor in range(SETORES):
                prox = (setor + 1) % SETORES
                elementos.append((interno[setor], externo[setor],
                                  externo[prox], interno[prox]))

    if len(nos) > 1000:
        raise RuntimeError("A malha excede os 1000 nós da Learning Edition.")

    linhas = [
        "*Heading",
        "** Célula 4x4 mm da Etapa 1; D=%s mm; t=%s mm" %
        (_numero(diametro), _numero(2.0 - diametro)),
        "** Coordenadas em mm, temperaturas em K, espessura 1 mm.",
        "*Node",
    ]
    for rotulo, (x, y) in enumerate(nos, 1):
        linhas.append("%d, %s, %s" % (rotulo, _numero(x), _numero(y)))
    linhas.append("*Element, type=DC2D4, elset=Solido")
    for rotulo, conectividade in enumerate(elementos, 1):
        linhas.append("%d, %s" % (rotulo, ", ".join(map(str, conectividade))))
    linhas.extend(_linhas_set("Hot_Walls", sorted(set(paredes["hot"]))))
    linhas.extend(_linhas_set("Cold_Walls", sorted(set(paredes["cold"]))))
    linhas.extend([
        "*Nset, nset=Solido, generate",
        "1, %d, 1" % len(nos),
        "*Solid Section, elset=Solido, material=Haynes282",
        "1.",
        "*Material, name=Haynes282",
        "*Conductivity",
    ])
    for temperatura, k in CONDUTIVIDADE:
        linhas.append("%s, %s" % (_numero(k * fator_k), _numero(temperatura)))
    linhas.extend([
        "*Density",
        "8.2e-06",
        "*Initial Conditions, type=TEMPERATURE",
        "Solido, %s" % _numero((t_hot + t_cold) / 2.0),
        "*Step, name=Conducao_Permanente, nlgeom=NO, amplitude=STEP",
        "*Heat Transfer, steady state, deltmx=0.",
        "1., 1., 1e-05, 1.",
        "*Controls, parameters=field, field=temperature",
        "0.0001, 0.0001",
        "*Boundary",
        "Cold_Walls, 11, 11, %s" % _numero(t_cold),
        "Hot_Walls, 11, 11, %s" % _numero(t_hot),
        "*Output, field, variable=PRESELECT",
        "*Output, history, frequency=0",
        "*End Step",
    ])
    destino_path.parent.mkdir(parents=True, exist_ok=True)
    destino_path.write_text("\n".join(linhas) + "\n", encoding="utf-8")
    return {"inp": destino_path, "nos": len(nos),
            "elementos": len(elementos)}
