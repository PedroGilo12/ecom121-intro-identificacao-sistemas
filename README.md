# Identificação de Sistemas — Métodos Determinísticos

**ECOM-121 – Introdução à Identificação de Sistemas**
Bacharelado em Engenharia de Computação — IC/UFAL — Período 2026.1

---

## Descrição

Implementação dos principais métodos determinísticos de identificação de sistemas a partir da resposta ao degrau unitário. O script processa séries temporais de saída, aplica filtragem passa-baixa, estima os parâmetros do modelo e avalia o ajuste por meio de métricas de erro.

---

## Métodos implementados

### Ziegler-Nichols (FOPDT)
Traça a reta tangente no ponto de máxima derivada da resposta ao degrau. Os parâmetros `θ` (atraso) e `τ` (constante de tempo) são obtidos pelas interseções dessa reta com os níveis inicial e final da saída.

### Hägglund (FOPDT)
Semelhante ao Ziegler-Nichols, mas determina `τ` usando o instante em que a reta tangente cruza o nível de 63,2% da variação total, reduzindo a sensibilidade a ruído no patamar final.

### Smith — 1ª ordem (FOPDT)
Utiliza os instantes `t₁` e `t₂` em que a saída atinge 28,3% e 63,2% da variação total:

```
τ = 1.5 · (t₂ − t₁)
θ = t₂ − τ
```

### Smith — 2ª ordem (SOPDT)
Calcula a razão `t₂₀/t₆₀` (instantes de 20% e 60%) e consulta tabelas para obter `ζ` e `τ`, identificando um modelo de segunda ordem com atraso.

### Mollenkamp (SOPDT)
Usa os instantes em que a saída atinge 15%, 45% e 75% da variação total para calcular `ζ` e `ωₙ` por fórmulas analíticas, sem necessidade de tabelas.

---

## Estrutura do projeto

```
.
├── process_data.py   # Script principal de identificação e avaliação
├── run.sh            # Executa o processamento em paralelo para todos os conjuntos
├── methods/
│   ├── ZieglerNichols.py
│   ├── Hagglund.py
│   ├── Smith.py
│   └── Mollenkamp.py
├── input/            # Dados de entrada (conjuntos 1–6)
└── figs/             # Figuras geradas automaticamente
```

---

## Como executar

**Um único conjunto:**
```bash
python3 process_data.py input/conjunto1.txt
```

**Todos os conjuntos em paralelo:**
```bash
bash run.sh
```

**Instalando as dependências:**
```bash
pip install -r requirements.txt
```

---

## Formato dos dados de entrada

Cada linha do arquivo `.txt` segue o formato:

```
<saída>,<tempo>
```

---

## Métricas de avaliação

| Métrica | Fórmula |
|---------|---------|
| MSE — Erro médio quadrático | `mean(e²)` |
| IAE — Integral do módulo do erro | `∫ |e| dt` |
| ISE — Integral dos erros ao quadrado | `∫ e² dt` |
| ITAE — Integral do módulo do erro × tempo | `∫ t·|e| dt` |

---

## Resultados

### Conjunto 1
![Conjunto 1](figs/conjunto1.png)

### Conjunto 2
![Conjunto 2](figs/conjunto2.png)

### Conjunto 3
![Conjunto 3](figs/conjunto3.png)

### Conjunto 4
![Conjunto 4](figs/conjunto4.png)

### Conjunto 5
![Conjunto 5](figs/conjunto5.png)

### Conjunto 6
![Conjunto 6](figs/conjunto6.png)
