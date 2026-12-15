# Análise dinâmica e representação em espaço de estados de um campo de produção de petróleo operado por BCS

**Rafael Costa Coutinho e Guilherme Rocha**  
**Universidade Federal da Bahia (UFBA)** — Engenharia de Controle e Automação Industrial

[**Relatório anterior em PDF**](Latex/relatorio.pdf) · [**Fonte LaTeX anterior**](Latex/main.tex) · [**Figuras**](Latex/figuras/)

> **Nota:** o PDF e sua fonte LaTeX foram preservados da versão anterior e não estão sincronizados com as seções e os resultados mais recentes deste README.

[**Link do Overleaf:**] https://www.overleaf.com/project/6ae0d320af9c0cf9ca3ff254/share#c41b476da81511afeff664c8f2cf3e40d7dc0bab7357b8e9

---

## Resumo

Este trabalho apresenta a análise dinâmica de um campo de produção de petróleo composto por dois poços equipados com **Bombeio Centrífugo Submerso (BCS)**, conectados a um *manifold* comum e a uma bomba *booster*. A partir de uma adaptação do modelo fenomenológico de Rønning (2011), representado por equações diferenciais-algébricas (DAE), foram investigadas as respostas do processo a perturbações operacionais, a linearização em torno de um ponto estacionário, a estabilidade local, as formas canônicas, a discretização, a controlabilidade e a observabilidade do modelo linearizado. Também foram estudados a estimação de estados e o projeto de controle por realimentação.

As simulações permitiram caracterizar a interação hidráulica entre os poços, identificar modos dinâmicos de diferentes escalas de tempo e comparar a representatividade das formulações linear e não linear. Também foram avaliadas realizações em espaço de estados nas formas controlável, observável e de Jordan, além das aproximações discretas pelos métodos de Euler explícito e retenção de ordem zero (ZOH). Para o modelo discreto, foram investigados a reconstrução dos estados por filtro de Kalman e o comportamento de controladores com e sem ação integral.

**Palavras-chave:** bombeio centrífugo submerso; modelo fenomenológico; espaço de estados; equações diferenciais-algébricas; estabilidade; formas canônicas; discretização; controlabilidade; observabilidade; filtro de Kalman; controle por realimentação.

### Conteúdo

1. [Introdução](#1-introdução)
2. [Campo de produção e modelo fenomenológico](#2-campo-de-produção-e-modelo-fenomenológico)
3. [Ponto de operação e respostas dinâmicas](#3-ponto-de-operação-e-respostas-dinâmicas)
4. [Linearização em espaço de estados](#4-linearização-em-espaço-de-estados)
5. [Análise de estabilidade](#5-análise-de-estabilidade)
6. [Formas canônicas](#6-formas-canônicas)
7. [Discretização do modelo linearizado](#7-discretização-do-modelo-linearizado)
8. [Controlabilidade e observabilidade](#8-controlabilidade-e-observabilidade)
9. [Estimação de vazões por filtro de Kalman](#9-estimação-de-vazões-por-filtro-de-kalman)
10. [Projeto de controlador por realimentação de estados](#10-projeto-de-controlador-por-realimentação-de-estados)
11. [Considerações finais](#11-considerações-finais)
12. [Arquivos, compilação e referência](#12-arquivos-compilação-e-referência)

---

## 1. Introdução

O Bombeio Centrífugo Submerso constitui um método de elevação artificial empregado quando a energia disponível no reservatório não permite alcançar as condições de produção desejadas. Sua aplicação é relevante em poços de elevada profundidade e em operações que demandam vazões expressivas. Entretanto, a operação de sistemas com BCS depende de restrições hidráulicas e operacionais, incluindo as pressões de fundo, as perdas de carga, o funcionamento das bombas e a regulagem das válvulas *choke*.

Em campos com múltiplos poços conectados a um *manifold*, a alteração de uma entrada operacional pode modificar as condições hidráulicas dos demais poços. Assim, a representação matemática do processo permite investigar a dinâmica conjunta do sistema sem introduzir perturbações diretamente na instalação física. A modelagem em espaço de estados é especialmente adequada nesse contexto por reunir, em uma mesma formulação, a evolução dos estados internos e a influência das entradas manipuladas.

**Objetivo:** analisar o comportamento dinâmico de um campo de dois poços operados por BCS, a partir do modelo fenomenológico não linear, e investigar a estabilidade, diferentes representações, a estimação de estados e o projeto de controle de seu modelo linearizado.

## 2. Campo de produção e modelo fenomenológico

O campo estudado possui **dois poços de produção**, cada um com uma BCS e uma válvula *choke*, interligados a um *manifold* comum. A jusante do *manifold*, uma bomba *booster* auxilia no transporte do fluido até as instalações de superfície. O acoplamento hidráulico entre os poços ocorre principalmente pela pressão do *manifold*, determinada pelas vazões recebidas e pela vazão encaminhada à linha de transporte.

<p align="center">
  <img src="Latex/figuras/20226.2model.drawio.png" alt="Fluxograma do campo de produção com dois poços, bombas BCS, manifold e bomba booster" width="265">
</p>
<p align="center"><sub><strong>Figura 1.</strong> Fluxograma do campo de produção de petróleo. Fonte: elaboração própria.</sub></p>

### 2.1. Representação diferencial-algébrica

O sistema é descrito por oito equações diferenciais ordinárias e quatro equações algébricas, organizadas na forma:

```math
\dot{\mathbf{x}}=f(\mathbf{x},\mathbf{z},\mathbf{u}),
\qquad
\mathbf{0}=g(\mathbf{x},\mathbf{z},\mathbf{u}).
```

Nessa representação, $`\mathbf{x}`$ reúne os estados diferenciais, $`\mathbf{z}`$ as variáveis algébricas e $`\mathbf{u}`$ as entradas operacionais:

```math
\mathbf{x}=\begin{bmatrix}
 p_{\mathrm{man}} & q_{\mathrm{tr}} & p_{\mathrm{FBHP},1} & p_{c,1} & \bar q_1 &
 p_{\mathrm{FBHP},2} & p_{c,2} & \bar q_2
\end{bmatrix}^{T}
```

```math
\mathbf{z}=\begin{bmatrix}
 p_{\mathrm{intake},1} & \Delta p_{\mathrm{BCS},1} &
 p_{\mathrm{intake},2} & \Delta p_{\mathrm{BCS},2}
\end{bmatrix}^{T}
```

```math
\mathbf{u}=\begin{bmatrix}
 f_{\mathrm{BP}} & p_{\mathrm{topside}} &
 f_{\mathrm{BCS},1} & \alpha_1 & f_{\mathrm{BCS},2} & \alpha_2
\end{bmatrix}^{T}.
```

As grandezas representam:

| Conjunto | Dimensão | Significado físico |
|:--|:--:|:--|
| $`\mathbf{x}`$ | $`8`$ | Pressão do *manifold*, vazão de transporte e três estados diferenciais por poço: pressão de fundo, pressão na entrada da *choke* e vazão média |
| $`\mathbf{z}`$ | $`4`$ | Pressão de entrada e incremento de pressão de cada BCS |
| $`\mathbf{u}`$ | $`6`$ | Frequência da *booster*, pressão *topside*, frequências das BCS e aberturas das duas *chokes* |

O modelo considera os balanços de massa e de quantidade de movimento, as perdas de pressão por atrito, as diferenças de altura, a resposta das válvulas e as curvas características das bombas. As **oito variáveis de estado** descrevem a dinâmica do processo; as **quatro variáveis algébricas** são determinadas pelas relações hidráulicas instantâneas.

Nas análises apresentadas, a pressão *topside* é mantida constante. Portanto, entre as seis entradas do modelo completo, **cinco são manipuladas** nas simulações de perturbação: $`f_{\mathrm{BP}}`$, $`f_{\mathrm{BCS},1}`$, $`\alpha_1`$, $`f_{\mathrm{BCS},2}`$ e $`\alpha_2`$.

## 3. Ponto de operação e respostas dinâmicas

### 3.1. Determinação do ponto estacionário

Para determinar o ponto de operação, foram fixadas as frequências da *booster* e das BCS em **45 Hz** e **50 Hz**, respectivamente. As aberturas das válvulas foram definidas como **0,8** e a pressão *topside* como **1 bar**. O equilíbrio foi calculado numericamente, impondo-se:

```math
 f(\mathbf{x}_{ss},\mathbf{z}_{ss},\mathbf{u}_{ss})=\mathbf{0},
 \qquad
 g(\mathbf{x}_{ss},\mathbf{z}_{ss},\mathbf{u}_{ss})=\mathbf{0}.
```

Os valores estacionários reportados são:

| Vetor | Variável / unidade | Valor | Variável / unidade | Valor |
|:--|:--|--:|:--|--:|
| $`\mathbf{x}_{ss}`$ | $`p_{\mathrm{man}}/\mathrm{bar}`$ | 66,9278 | $`q_{\mathrm{tr}}/(\mathrm{m}^3/\mathrm{h})`$ | 175,9557 |
| | $`p_{\mathrm{FBHP},1}/\mathrm{bar}`$ | 224,3109 | $`p_{c,1}/\mathrm{bar}`$ | 143,9351 |
| | $`\bar q_1/(\mathrm{m}^3/\mathrm{h})`$ | 90,4961 | $`p_{\mathrm{FBHP},2}/\mathrm{bar}`$ | 205,0449 |
| | $`p_{c,2}/\mathrm{bar}`$ | 135,6019 | $`\bar q_2/(\mathrm{m}^3/\mathrm{h})`$ | 85,4595 |
| $`\mathbf{z}_{ss}`$ | $`p_{\mathrm{intake},1}/\mathrm{bar}`$ | 189,8151 | $`\Delta p_{\mathrm{BCS},1}/\mathrm{bar}`$ | 76,7618 |
| | $`p_{\mathrm{intake},2}/\mathrm{bar}`$ | 168,6196 | $`\Delta p_{\mathrm{BCS},2}/\mathrm{bar}`$ | 82,5215 |

O maior resíduo estacionário informado na execução MATLAB foi **5,427964958890 × 10⁻¹²**. O valor indica que as equações de equilíbrio foram atendidas numericamente para o ponto calculado; não constitui, por si só, uma validação física do modelo.

### 3.2. Perturbações individuais nas entradas

Foram aplicados pulsos independentes às entradas manipuladas, mantendo as demais entradas nos respectivos valores nominais. As amplitudes utilizadas foram de **2 Hz** para as frequências e de **0,03** para as aberturas das válvulas *choke*. Após cada pulso, a entrada retorna ao valor de referência, permitindo observar o transitório e a recuperação do sistema.

Como exemplo, as figuras seguintes apresentam a perturbação na frequência da BCS do primeiro poço e suas consequências para as variáveis dinâmicas e algébricas.

<p align="center">
  <img src="Latex/figuras/sistema_entradas.png" alt="Entradas do campo durante o pulso de frequência na BCS do poço 1" width="840">
</p>
<p align="center"><sub><strong>Figura 2.</strong> Perturbação na frequência da BCS do poço 1, com as demais entradas mantidas nos valores nominais. Fonte: elaboração própria.</sub></p>

<p align="center">
  <img src="Latex/figuras/sistema_saidas.png" alt="Respostas dos oito estados diferenciais ao pulso na frequência da BCS 1" width="840">
</p>
<p align="center"><sub><strong>Figura 3.</strong> Respostas dos oito estados diferenciais às perturbações na BCS do primeiro poço. Fonte: elaboração própria.</sub></p>

O aumento da frequência de uma BCS modifica diretamente as condições hidráulicas de seu poço e, por meio do *manifold*, pode afetar também a vazão total e as pressões associadas ao outro poço. As trajetórias mostram, assim, a natureza multivariável e acoplada do processo. Após a retirada da perturbação, as variáveis evoluem em direção às condições de equilíbrio. Os valores finais reportados no terminal foram:

| Entrada perturbada | Pressão final do manifold (bar) | Vazão final de transporte (m³/h) |
|:--|--:|--:|
| Frequência da booster | 66,90813 | 175,93888 |
| Frequência da BCS do poço 1 | 66,93751 | 175,96399 |
| Abertura da choke do poço 1 | 66,93201 | 175,95928 |
| Frequência da BCS do poço 2 | 66,93894 | 175,96521 |
| Abertura da choke do poço 2 | 66,93249 | 175,95969 |

Esses valores são os finais da janela simulada; pequenas diferenças em relação ao equilíbrio não devem ser interpretadas como novos estados estacionários sem análise adicional.

### 3.3. Comportamento das variáveis algébricas

As pressões de entrada das BCS e os incrementos de pressão correspondentes não constituem estados diferenciais adicionais. Essas grandezas são determinadas pelas restrições algébricas do modelo e acompanham as mudanças nas condições de operação.

<p align="center">
  <img src="Latex/figuras/sistema_algebricas.png" alt="Pressões de entrada e incrementos de pressão das duas bombas BCS" width="800">
</p>
<p align="center"><sub><strong>Figura 4.</strong> Respostas das pressões de entrada e dos incrementos de pressão das BCS durante a perturbação no poço 1. Fonte: elaboração própria.</sub></p>

A variação das pressões algébricas evidencia tanto o efeito direto sobre a BCS perturbada quanto o acoplamento com o restante do sistema.

## 4. Linearização em espaço de estados

A linearização foi realizada por expansão de Taylor de primeira ordem em torno do ponto estacionário $`(\mathbf{x}_{ss},\mathbf{z}_{ss},\mathbf{u}_{ss})`$. **As variáveis com chapéu representam desvios absolutos (dimensionais), e não desvios percentuais**:

```math
\hat{\mathbf{x}}=\mathbf{x}-\mathbf{x}_{ss},\qquad
\hat{\mathbf{z}}=\mathbf{z}-\mathbf{z}_{ss},\qquad
\hat{\mathbf{u}}=\mathbf{u}-\mathbf{u}_{ss}.
```

### 4.1. Jacobianas e eliminação das variáveis algébricas

A expansão linearizada do sistema DAE resulta em:

```math
\dot{\hat{\mathbf{x}}}=
\mathbf{F}_x\hat{\mathbf{x}}+
\mathbf{F}_z\hat{\mathbf{z}}+
\mathbf{F}_u\hat{\mathbf{u}},
```

```math
\mathbf{0}=
\mathbf{G}_x\hat{\mathbf{x}}+
\mathbf{G}_z\hat{\mathbf{z}}+
\mathbf{G}_u\hat{\mathbf{u}},
```

em que $`\mathbf{F}_x`$, $`\mathbf{F}_z`$, $`\mathbf{F}_u`$, $`\mathbf{G}_x`$, $`\mathbf{G}_z`$ e $`\mathbf{G}_u`$ são matrizes jacobianas avaliadas no ponto de operação.

Admitindo $`\mathbf{G}_z`$ não singular, as variáveis algébricas podem ser eliminadas da equação dinâmica:

```math
\hat{\mathbf{z}}=-\mathbf{G}_z^{-1}\mathbf{G}_x\hat{\mathbf{x}}
-\mathbf{G}_z^{-1}\mathbf{G}_u\hat{\mathbf{u}}.
```

Assim, as matrizes do modelo linearizado são dadas por:

```math
\boxed{\mathbf{A}=\mathbf{F}_x-\mathbf{F}_z\mathbf{G}_z^{-1}\mathbf{G}_x}
```

```math
\boxed{\mathbf{B}=\mathbf{F}_u-\mathbf{F}_z\mathbf{G}_z^{-1}\mathbf{G}_u}
```

A representação resultante em espaço de estados é:

```math
\dot{\hat{\mathbf{x}}}=\mathbf{A}\hat{\mathbf{x}}+
\mathbf{B}\hat{\mathbf{u}},
\qquad
\hat{\mathbf{y}}=\mathbf{C}\hat{\mathbf{x}}.
```

Com a pressão *topside* mantida constante, a representação utilizada nas análises apresenta $`\mathbf{A}\in\mathbb{R}^{8\times8}`$, $`\mathbf{B}\in\mathbb{R}^{8\times5}`$ e $`\mathbf{C}=\mathbf{I}_8`$. As quatro variáveis algébricas são recuperadas separadamente pela relação linearizada anterior. Na execução apresentada, os máximos de módulo de Fz e Gu foram nulos na precisão impressa, e o condicionamento recíproco informado para Gz foi 0,25.

### 4.2. Comparação entre os modelos linear e não linear

Para avaliar a representatividade local, foram consideradas perturbações na frequência $`f_{\mathrm{BCS},1}`$, selecionando como variável de comparação o **incremento de pressão da BCS do primeiro poço**, $`\Delta p_{\mathrm{BCS},1}`$.

O ensaio parte de **50 Hz** e aplica inicialmente uma perturbação pequena para **55 Hz**, permitindo avaliar o comportamento na vizinhança do ponto de linearização. Posteriormente, a frequência é elevada para **65 Hz**, condição mais distante do equilíbrio, antes de retornar ao valor nominal.

<p align="center">
  <img src="Latex/figuras/comparacao.png" alt="Comparação linear e não linear do incremento de pressão da BCS 1" width="680">
</p>
<p align="center"><sub><strong>Figura 5.</strong> Comparação das respostas dos modelos linearizado e não linear para o incremento de pressão da BCS do poço 1. Fonte: elaboração própria.</sub></p>

As respostas apresentam maior concordância para a perturbação de pequena amplitude. Quando a entrada atinge 65 Hz, a diferença entre as curvas se torna mais evidente, condizente com a natureza **local** de um modelo obtido por linearização de primeira ordem. Assim, a precisão da aproximação depende da distância em relação ao ponto de operação. No terminal, o erro absoluto máximo da variável comparada foi **0,861709 bar** no intervalo de 55 Hz e **7,894995 bar** no intervalo de 65 Hz. O maior erro em todo o ensaio também foi **7,894995 bar**. Esses valores se referem a este ensaio e não quantificam o erro de todas as variáveis ou de outras perturbações.

## 5. Análise de estabilidade

A estabilidade foi avaliada pelos autovalores da matriz dinâmica $`\mathbf{A}`$. Para o modelo linear contínuo, a estabilidade assintótica é satisfeita quando todos os autovalores possuem parte real estritamente negativa:

```math
\mathrm{Re}(\lambda_i) < 0.
```

Os oito autovalores obtidos no ponto de operação são:

| Autovalor | Valor / $`\mathrm{s}^{-1}`$ | Autovalor | Valor / $`\mathrm{s}^{-1}`$ |
|:--:|--:|:--:|--:|
| $`\lambda_1`$ | −203,1294 | $`\lambda_5`$ | −0,3850 |
| $`\lambda_2`$ | −148,9941 | $`\lambda_6`$ | −0,0676 |
| $`\lambda_3`$ | −2,4261 | $`\lambda_7`$ | −0,0553 |
| $`\lambda_4`$ | −0,4084 | $`\lambda_8`$ | −0,0182 |

Todos apresentam parte real negativa. A diferença entre seus módulos indica a coexistência de **modos rápidos e lentos**, característica importante da resposta dinâmica do campo.

### 5.1. Trajetórias no espaço de estados

Para complementar a análise espectral, foram consideradas **12 condições iniciais** próximas ao equilíbrio, com variações limitadas a **±5%** dos respectivos valores estacionários. As trajetórias do sistema linear homogêneo são determinadas pela solução:

```math
\hat{\mathbf{x}}(t)=e^{\mathbf{A}t}\hat{\mathbf{x}}(0).
```

<p align="center">
  <img src="Latex/figuras/estabilidade.png" alt="Três projeções tridimensionais das trajetórias no espaço de estados" width="840">
</p>
<p align="center"><sub><strong>Figura 6.</strong> Projeções do espaço de estados para diferentes condições iniciais próximas ao equilíbrio. A origem corresponde ao desvio nulo. Fonte: elaboração própria.</sub></p>

A convergência das trajetórias para a origem é consistente com a distribuição dos autovalores no semiplano esquerdo. A conclusão é de **estabilidade assintótica do modelo linearizado e estabilidade local do equilíbrio do sistema não linear**, sob as hipóteses de regularidade aplicáveis; não constitui prova de estabilidade global.

## 6. Formas canônicas

A partir do modelo linear em espaço de estados, foi obtida a matriz de funções de transferência:

```math
\mathbf{G}(s)=\mathbf{C}(s\mathbf{I}-\mathbf{A})^{-1}\mathbf{B}.
```

Como foram consideradas oito saídas e cinco entradas manipuladas, a matriz de transferência possui dimensão **8 × 5**, totalizando **40 funções de transferência SISO**.

Para analisar as formas canônicas, selecionou-se a relação entre a frequência da BCS do poço 1 e a vazão média correspondente:

```math
G(s)=\frac{\bar Q_1(s)}{F_{\mathrm{BCS},1}(s)}.
```

Após a redução numérica por cancelamento de polos e zeros comuns, com tolerância de $`10^{-5}`$, foi obtida uma realização SISO de **sexta ordem**.

### 6.1. Forma canônica controlável

A matriz de estados da realização controlável apresenta os coeficientes do polinômio característico na primeira linha e elementos unitários na subdiagonal:

```math
\mathbf{A}_c\approx
\begin{bmatrix}
-204{,}0638 & -190{,}0854 & -55{,}9060 & -5{,}4805 & -0{,}20156 & -0{,}002169\\
1&0&0&0&0&0\\
0&1&0&0&0&0\\
0&0&1&0&0&0\\
0&0&0&1&0&0\\
0&0&0&0&1&0
\end{bmatrix}.
```

Os vetores de entrada e de saída correspondentes são:

```math
\mathbf{B}_c=\begin{bmatrix}1&0&0&0&0&0\end{bmatrix}^{T}
```

```math
\mathbf{C}_c\approx\begin{bmatrix}
385{,}2165 & 297{,}6027 & 70{,}6511 & 5{,}8657 & 0{,}182525 & 0{,}001676
\end{bmatrix}.
```

### 6.2. Forma canônica observável

A forma observável foi obtida pela relação de dualidade com a realização controlável:

```math
\mathbf{A}_o=\mathbf{A}_c^{T}\approx
\begin{bmatrix}
-204{,}0638&1&0&0&0&0\\
-190{,}0854&0&1&0&0&0\\
-55{,}9060&0&0&1&0&0\\
-5{,}4805&0&0&0&1&0\\
-0{,}20156&0&0&0&0&1\\
-0{,}002169&0&0&0&0&0
\end{bmatrix}.
```

As matrizes restantes satisfazem $`\mathbf{B}_o=\mathbf{C}_c^T`$ e $`\mathbf{C}_o=\mathbf{B}_c^T`$. A organização interna é diferente, mas a função de transferência é preservada.

### 6.3. Forma de Jordan

Para a realização reduzida analisada, os autovalores são distintos e a matriz de autovetores é inversível. Dessa forma, foi obtida uma representação aproximadamente diagonal:

```math
\mathbf{A}_J\approx
\begin{bmatrix}
-203{,}1294&0&0&0&0&0\\
0&-0{,}4084&0&0&0&0\\
0&0&-0{,}3850&0&0&0\\
0&0&0&-0{,}06755&0&0\\
0&0&0&0&-0{,}05526&0\\
0&0&0&0&0&-0{,}01819
\end{bmatrix}.
```

A transformação de similaridade, com $`\mathbf{V}`$ formada pelos autovetores da matriz controlável, é definida por:

```math
\mathbf{A}_J=\mathbf{V}^{-1}\mathbf{A}_c\mathbf{V},\qquad
\mathbf{B}_J=\mathbf{V}^{-1}\mathbf{B}_c,\qquad
\mathbf{C}_J=\mathbf{C}_c\mathbf{V}.
```

### 6.4. Comparação das realizações

As três representações foram submetidas ao mesmo **degrau unitário**, aplicado após 20 s nas simulações. Embora os estados internos assumam trajetórias e escalas distintas em cada sistema de coordenadas, as saídas correspondentes representam a mesma relação entrada–saída, salvo diferenças de precisão numérica.

<p align="center">
  <img src="Latex/figuras/canonicas.png" alt="Estados e saídas nas formas canônicas controlável, observável e de Jordan" width="840">
</p>
<p align="center"><sub><strong>Figura 7.</strong> Respostas dos estados e da saída nas formas controlável, observável e de Jordan, submetidas ao mesmo degrau unitário. Fonte: elaboração própria.</sub></p>

Na execução MATLAB, os erros máximos entre as saídas das formas controlável e observável e entre as formas controlável e Jordan/Schur foram, respectivamente, **2,287059 × 10⁻¹⁴** e **1,305622 × 10⁻¹³**. Esses valores correspondem à comparação numérica do ensaio, não a uma prova de equivalência exata em aritmética finita.

As três realizações não possuem necessariamente os mesmos estados físicos. Elas representam diferentes coordenadas internas de uma mesma dinâmica reduzida, cuja **equivalência relevante é a relação entre entrada e saída**.

## 7. Discretização do modelo linearizado

A representação linear contínua foi discretizada por **Euler explícito com subpassos** e por **retenção de ordem zero (ZOH)**. Para distinguir uma escolha de projeto de uma exigência numérica, utilizam-se dois intervalos: o período de amostragem de controle $`T_s`$ e o passo interno de integração de Euler $`h`$.

### 7.1. Euler explícito com subpassos

No passo interno $`h`$, a aproximação de Euler é

```math
\mathbf{A}_{h,E}=\mathbf{I}+h\mathbf{A},\qquad
\mathbf{B}_{h,E}=h\mathbf{B}.
```

Mantendo a entrada constante durante $`M`$ subpassos, com $`T_s=Mh`$, a atualização entre amostras é

```math
\mathbf{A}_{d,E}=(\mathbf{I}+h\mathbf{A})^M,\qquad
\mathbf{B}_{d,E}=\sum_{i=0}^{M-1}(\mathbf{I}+h\mathbf{A})^i h\mathbf{B}.
```

As matrizes são calculadas por potência de uma matriz aumentada, sem utilizar a inversa de $`\mathbf{A}`$. O resultado é equivalente a executar os $`M`$ subpassos de Euler com a mesma entrada.

### 7.2. Retenção de ordem zero — ZOH

Para entrada constante entre duas amostras, o ZOH produz

```math
\mathbf{A}_{d,Z}=e^{\mathbf{A}T_s},\qquad
\mathbf{B}_{d,Z}=\int_0^{T_s} e^{\mathbf{A}\tau}\mathbf{B}\,d\tau.
```

Essa discretização representa exatamente o modelo linear nos instantes amostrados, sob a hipótese de retenção de ordem zero. Ela não implica que a evolução entre amostras tenha sido medida ou observada.

### 7.3. Escolha dos intervalos

Para esta comparação foi adotado **$`T_s=0{,}1`$ s** como exemplo configurável. Esse período é utilizado nas etapas de observabilidade, estimação e controle, mas **não é uma especificação validada para a instalação**. A definição para uso real depende da dinâmica de interesse, dos sensores, atuadores e requisitos de desempenho.

A estabilidade de Euler impõe, para os polos estáveis analisados,

```math
h\lt h_{\max}=\min_i\frac{-2\mathrm{Re}(\lambda_i)}{|\lambda_i|^2}.
```

Para o modelo fornecido, obtém-se $`h_{\max}\approx 0{,}009846`$ s. Como estabilidade não garante precisão, o exemplo adota também $`h\leq0{,}02/\max_i|\lambda_i|`$. O valor efetivo é escolhido para que $`T_s/h`$ seja inteiro:

```math
M=\left\lceil\frac{T_s}{h_{\mathrm{alvo}}}\right\rceil,
\qquad h=\frac{T_s}{M}.
```

Para a matriz incluída no pacote, resultam **M = 1016 subpassos** e **h ≈ 0,000098425 s**. É um critério de comparação, não uma garantia universal de erro: a precisão ainda deve ser verificada para as variáveis e perturbações de interesse.

### 7.4. Comparação das respostas

Aplicou-se um degrau de **+1 Hz** em $`f_{\mathrm{BCS},1}`$ durante aproximadamente 240 s. A Figura 8 compara os oito estados e uma variável algébrica. Euler e ZOH são mostrados nos mesmos instantes de amostragem; a solução contínua é calculada em uma malha mais densa.

<p align="center">
  <img src="Latex/figuras/discretizacao.png" alt="Comparação contínua, Euler com subpassos e ZOH" width="840">
</p>
<p align="center"><sub><strong>Figura 8.</strong> Respostas contínuas e discretas para um degrau na frequência da BCS do poço 1. Fonte: simulação em MATLAB fornecida.</sub></p>

A escala de 240 s comprime os modos rápidos. Por isso, a Figura 8a apresenta o início da resposta de $`\bar q_1`$ em uma malha de passo $`h`$ e marca as amostras do controle. Na execução MATLAB informada, o erro máximo no detalhe do transitório foi **0,00703836 m³/h**, ou **0,3733%** da variação máxima. O erro máximo impresso entre os estados nos instantes amostrados foi **1,36272 × 10⁻⁵**, calculado sobre componentes com unidades distintas; não deve ser interpretado como uma grandeza física única. A figura corresponde ao arquivo gerado na execução MATLAB fornecida.

<p align="center">
  <img src="Latex/figuras/discretizacao_transitorio_rapido.png" alt="Detalhe do transitório rápido e das amostras de controle" width="840">
</p>
<p align="center"><sub><strong>Figura 8a.</strong> Detalhe inicial da resposta contínua e da aproximação de Euler, com as amostras do controlador. Fonte: simulação em MATLAB fornecida.</sub></p>

No caso ilustrado, a constante de tempo do modo mais rápido é aproximadamente **0,00492 s**. Assim, 0,1 s equivale a cerca de 20 dessas constantes de tempo e **não resolve esse transitório nas medições**. O gráfico detalhado distingue a precisão da integração da informação que estaria disponível ao controlador. Portanto, 0,1 s é apenas uma comparação numérica; caso o controlador precise observar ou atuar sobre esse modo, será necessário investigar um período mais curto, observando também as limitações dos sensores e atuadores.

---

## 8. Controlabilidade e observabilidade

A controlabilidade e a observabilidade foram avaliadas para o modelo linearizado em torno do ponto de operação da Seção 3. A primeira propriedade permite investigar se as entradas disponíveis são capazes de conduzir os estados a uma condição desejada; a segunda examina se os estados podem ser reconstruídos a partir das saídas consideradas medidas.

Para essas análises, utilizou-se o modelo ZOH com o período de controle ilustrativo de **0,1 s** definido na Seção 7. Os scripts carregam as matrizes discretas geradas pela etapa 5 e verificam sua compatibilidade com o modelo linear. Esse período é independente do subpasso de Euler e não foi validado para a instalação real.

### 8.1. Matriz de controlabilidade

Para as oito variáveis de estado e as cinco entradas manipuladas, a equação de estados discreta em desvios é

```math
\hat{\mathbf{x}}[k+1]=\mathbf{A}_d\hat{\mathbf{x}}[k]
+\mathbf{B}_d\hat{\mathbf{u}}[k].
```

A matriz de controlabilidade de Kalman é construída a partir das matrizes discretas, conforme a análise de sistemas lineares em espaço de estados (KALMAN, 1963):

```math
\mathcal{C}_d=\begin{bmatrix}
\mathbf{B}_d & \mathbf{A}_d\mathbf{B}_d &
\mathbf{A}_d^2\mathbf{B}_d & \cdots &
\mathbf{A}_d^7\mathbf{B}_d
\end{bmatrix}.
```

Como cada bloco possui cinco colunas, $`\mathcal{C}_d`$ apresenta dimensão **8 × 40**. Para o sistema linear discreto, a condição de controlabilidade é

```math
\mathrm{posto}(\mathcal{C}_d)=8.
```

Na execução MATLAB, o cálculo de posto da matriz de controlabilidade discreta forneceu **8/8** para o conjunto das cinco entradas. Nas análises individuais, os postos numéricos obtidos para as cinco entradas, na ordem apresentada na Seção 2, foram **7, 7, 8, 7, 8**. Esses resultados são sensíveis à tolerância numérica. O resultado conjunto indica que as entradas, quando utilizadas simultaneamente, fornecem a possibilidade de atuação sobre os oito estados no modelo analisado; ele não implica que uma única entrada apresente a mesma capacidade.

O menor valor singular de $`\mathcal{C}_d`$, sem normalização, foi impresso como **0,0033** (arredondado). O cálculo da matriz de controlabilidade contínua bruta retornou **2/8**, acompanhado de aviso sobre condicionamento. Como as linhas e colunas envolvem variáveis com diferentes unidades e escalas e as potências da matriz podem ampliar problemas numéricos, esses postos devem ser interpretados com cuidado. A discrepância, isoladamente, não comprova perda teórica de controlabilidade no sistema contínuo. O resultado não constitui uma avaliação de limites físicos dos atuadores nem uma garantia de controlabilidade global da planta não linear.

### 8.2. Transferência entre estados em horizonte finito

Para ilustrar o teste anterior, foi calculada uma sequência de entradas capaz de conduzir o modelo discreto de uma condição inicial até um estado desejado em aproximadamente 4 s. Com o período ilustrativo de 0,1 s, isso corresponde a **40 amostras**, preservando o horizonte físico do ensaio. Define-se para esse horizonte $`\mathcal{C}_{d,N}=[\mathbf{B}_d\;\mathbf{A}_d\mathbf{B}_d\;\cdots\;\mathbf{A}_d^{N-1}\mathbf{B}_d]`$. A evolução do sistema permite escrever

```math
\hat{\mathbf{x}}[N]-\mathbf{A}_d^N\hat{\mathbf{x}}[0]
=\mathcal{C}_{d,N}\,\mathbf{U}_{\mathrm{rev}},
\qquad N=40,
```

em que $`\mathbf{U}_{\mathrm{rev}}`$ reúne as entradas na ordem inversa, de $`\hat{\mathbf{u}}[N-1]`$ até $`\hat{\mathbf{u}}[0]`$. Adotou-se condição inicial de desvio nulo e o seguinte vetor de estados desejado:

```math
\hat{\mathbf{x}}_{\mathrm{alvo}}=\begin{bmatrix}
0{,}2 & 0{,}5 & -0{,}1 & 0{,}1 & 0{,}25 & -0{,}1 & 0{,}1 & 0{,}25
\end{bmatrix}^{T}.
```

Os componentes são expressos nas unidades de cada estado, isto é, bar para as pressões e m³/h para as vazões. Como existem 200 componentes de entrada para oito equações, utilizou-se a pseudoinversa para obter uma solução de norma mínima em variáveis normalizadas. A solução foi calculada por

```math
\mathbf{U}_{\mathrm{rev}}=\mathbf{W}
\left(\mathcal{C}_{d,N}\mathbf{W}\right)^{+}
\left(\hat{\mathbf{x}}_{\mathrm{alvo}}-
\mathbf{A}_d^N\hat{\mathbf{x}}[0]\right),
```

com $`\mathbf{W}=\mathbf{I}_{N}\otimes\mathrm{diag}(2,2,0{,}03,2,0{,}03)`$. As escalas adotadas distinguem as variações de frequência das variações de abertura das válvulas. Elas definem a ponderação usada na solução, mas **não representam restrições de operação**.

Na execução MATLAB informada, o erro terminal foi **1,763954 × 10⁻¹⁵** na norma dos componentes em suas respectivas unidades. As Figuras 9 e 10 apresentam as trajetórias e as entradas geradas no MATLAB e fornecidas junto com os resultados. O horizonte efetivo é de **4 s**, correspondente a 40 intervalos de amostragem.

<p align="center">
  <img src="Latex/figuras/controlabilidade_estados.png" alt="Trajetórias dos oito estados e condições de chegada no ensaio de controlabilidade" width="840">
</p>
<p align="center"><sub><strong>Figura 9.</strong> Trajetórias dos desvios de estado na transferência em horizonte finito; os marcadores indicam os valores desejados. Fonte: simulação em MATLAB fornecida.</sub></p>

<p align="center">
  <img src="Latex/figuras/controlabilidade_entradas.png" alt="Sequências das cinco entradas manipuladas no ensaio de controlabilidade" width="840">
</p>
<p align="center"><sub><strong>Figura 10.</strong> Sequências de entrada utilizadas para atingir o vetor de estados desejado. Fonte: simulação em MATLAB fornecida.</sub></p>

No terminal MATLAB, os maiores módulos das variações foram **1,8309 Hz** em $`f_{\mathrm{BP}}`$, **0,3983 Hz** em $`f_{\mathrm{BCS},1}`$, **0,0043** em $`\alpha_1`$, **0,4419 Hz** em $`f_{\mathrm{BCS},2}`$ e **0,0046** em $`\alpha_2`$. O cálculo demonstra uma propriedade do modelo linear para o alvo escolhido; a viabilidade operacional requer ainda avaliar limites e velocidade de atuação de cada equipamento.

### 8.3. Matriz de observabilidade

A observabilidade foi examinada por meio da matriz

```math
\mathcal{O}_d=\begin{bmatrix}
\mathbf{C}_m\\
\mathbf{C}_m\mathbf{A}_d\\
\mathbf{C}_m\mathbf{A}_d^2\\
\vdots\\
\mathbf{C}_m\mathbf{A}_d^7
\end{bmatrix},
\qquad
\mathrm{posto}(\mathcal{O}_d)=8,
```

em que $`\mathbf{C}_m`$ seleciona as saídas medidas. Se todos os estados são medidos diretamente, como na escolha $`\mathbf{C}=\mathbf{I}_8`$ da Seção 4, o posto completo é imediato. Para estudar uma situação com medições parciais, foram consideradas disponíveis apenas a pressão do *manifold*, a vazão de transporte e as vazões médias dos dois poços:

```math
\mathbf{y}_m=\begin{bmatrix}
 p_{\mathrm{man}} & q_{\mathrm{tr}} & \bar q_1 & \bar q_2
\end{bmatrix}^{T}.
```

Para esse conjunto hipotético de quatro medições, a verificação da matriz fornecida resultou em **posto numérico 8** e menor valor singular aproximadamente **0,02416**. O resultado indica que os oito estados do modelo discreto são reconstruíveis no caso estudado, sob as hipóteses do modelo e com entradas conhecidas. A escolha das quatro grandezas é uma hipótese da simulação e não comprova a disponibilidade desses sensores no campo.

---

## 9. Estimação de vazões por filtro de Kalman

O ensaio retoma a estrutura simples anterior: uma simulação, uma realização de ruído e um degrau de entrada. As vazões de transporte e dos dois poços são estimadas sem medições diretas de vazão. O filtro mantém os oito estados internamente, pois as equações são acopladas; as cinco pressões medidas, suas estimativas internas e as três vazões estimadas são apresentadas para análise. Os valores simulados servem somente para comparação e não são fornecidos ao filtro.

### 9.1. Medições e observabilidade

São medidas hipoteticamente as cinco pressões de estado: $`p_{man}`$, $`p_{FBHP,1}`$, $`p_{choke,1}`$, $`p_{FBHP,2}`$ e $`p_{choke,2}`$. As vazões $`q_{tr}`$, $`q_{mean,1}`$ e $`q_{mean,2}`$ não entram no vetor de medição; tampouco são usadas as pressões algébricas. A disponibilidade dessas pressões deve ser confirmada na instalação.

A matriz discreta de observabilidade desse conjunto apresenta posto numérico **8/8**, com menor valor singular aproximadamente **0,001790** para as matrizes salvas e $`T_s=0{,}1`$ s. O posto completo não garante precisão: escalas, condicionamento, ruído e erros de modelo também importam. A Seção 8.3 usa outra seleção de sensores, em um ensaio separado.

### 9.2. Modelo e filtro

A planta linear simulada, em desvios em relação ao ponto estacionário, é dada por

```math
\Delta x_{k+1}=A_d\Delta x_k+B_d\Delta u_k+w_k,\qquad y_k=C_m\Delta x_k+v_k.
```

$`C_m`$ seleciona as cinco pressões de estado. Neste modelo, a alimentação direta é nula. Os ruídos de processo e medição são gaussianos independentes, com covariâncias $`Q_d`$ e $`R`$. Para ruído hipotético pequeno, adotou-se $`R=0{,}005^2 I_5`$ em bar². A covariância de processo é obtida por

```math
Q_d=\int_0^{T_s} e^{A\tau}Q_c e^{A^T\tau}d\tau,\qquad Q_c=\frac{\mathrm{diag}(\sigma_{ref}^2)}{0{,}5},
```

com $`\sigma_{ref}=[0{,}001,0{,}002,0{,}001,0{,}001,0{,}002,0{,}001,0{,}001,0{,}002]^T`$, nas unidades dos respectivos estados. O denominador de 0,5 s é uma referência para a intensidade hipotética, **não o período de amostragem**. A integral é calculada por subintervalos. Essas covariâncias não foram identificadas em dados reais.

Como no ensaio anterior, o modelo utilizado pelo filtro difere ligeiramente do modelo da planta, por hipótese didática:

```math
A_o=e^{\beta T_s}A_d,\qquad \beta=\frac{\ln(1{,}01)}{0{,}5}.
```

Em cada amostra, o filtro prevê e corrige o estado:

```math
\hat{x}_{k|k-1}=A_o\hat{x}_{k-1|k-1}+B_d\Delta u_{k-1},\qquad P^-_k=A_oP_{k-1}A_o^T+Q_d,
```

```math
K_k=P^-_k C_m^T(C_mP^-_kC_m^T+R)^{-1},\qquad \hat{x}_{k|k}=\hat{x}_{k|k-1}+K_k(y_k-C_m\hat{x}_{k|k-1}).
```

A covariância é atualizada pela forma de Joseph. O descasamento acima não é um erro de ganho de 10% nem um valor medido em campo. O estimador não foi conectado ao controlador da Seção 10.

### 9.3. Ensaio e resultados

O período de amostragem é **0,1 s**, com duração de **500 s**. Os estados da planta começam com desvio 0,2 e os do filtro com −0,2, nas unidades de cada grandeza. Aos **30 s**, aplica-se um degrau de **+2 Hz** na frequência da BCS 1. A semente no MATLAB é 42. A raiz do erro quadrático médio (RMSE) é calculada para cada estado no intervalo de **50 a 500 s**, usando todas as amostras da janela:

```math
\mathrm{RMSE}_{est,i}=\sqrt{\frac{1}{M}\sum_{k\in J}(\Delta x_{i,k}-\hat{x}_{i,k|k})^2}.
```

Para as cinco pressões também é calculado o RMSE da **medição**, comparando a pressão simulada com o valor medido com ruído. Assim, o RMSE da estimativa e o RMSE da medição são distintos. As três vazões não são medidas, portanto não têm RMSE de medição. O estado simulado é conhecido apenas para avaliar este ensaio; não está disponível ao filtro na operação real.

> **Figuras pendentes:** os gráficos das Figuras 11, 11a e 11b são prévias independentes em Python, não as figuras da execução MATLAB cujos resultados aparecem na tabela. As prévias podem apresentar valores diferentes. O ZIP de figuras recebido não continha os três PNGs desta etapa; execute novamente o script para gerar e copiar as figuras MATLAB antes de compará-las com a tabela.

<p align="center"><img src="Latex/figuras/kalman_vazoes.png" alt="Vazões simuladas e estimadas pelo filtro" width="840"></p>
<p align="center"><sub><strong>Figura 11.</strong> Vazões simuladas e estimadas. A imagem incluída inicialmente é uma prévia Python; a etapa 7 a substitui pelo gráfico MATLAB.</sub></p>

<p align="center"><img src="Latex/figuras/kalman_estados_medidos.png" alt="Estados simulados, estimados e pressões medidas" width="840"></p>
<p align="center"><sub><strong>Figura 11a.</strong> Oito estados: nas pressões, mostra-se também a medição ruidosa; nas vazões, apenas os valores simulado e estimado. Prévia Python substituída na execução MATLAB.</sub></p>

<p align="center"><img src="Latex/figuras/kalman_erros.png" alt="Erros de estimação e medição" width="840"></p>
<p align="center"><sub><strong>Figura 11b.</strong> Erro de estimação (simulado menos estimado) e, para as pressões, erro de medição (simulado menos medido). Prévia Python substituída na execução MATLAB.</sub></p>

Na execução MATLAB fornecida, obtiveram-se os RMSEs a seguir na janela de **50 a 500 s**. O erro de estimação compara o estado simulado com a estimativa interna do filtro; o erro de medição compara a pressão simulada com a leitura ruidosa.

| Estado | Situação | RMSE de estimação | RMSE de medição | Unidade |
|:--|:--|--:|--:|:--|
| Pressão do manifold (`P_man`) | Medida | 0,0187852 | 0,0050301 | bar |
| Vazão de transporte (`q_tr`) | Não medida | 0,0181648 | — | m³/h |
| Pressão de fundo do poço 1 (`P_fbhp_1`) | Medida | 0,0501627 | 0,00504719 | bar |
| Pressão na choke do poço 1 (`P_choke_1`) | Medida | 0,0760641 | 0,00499056 | bar |
| Vazão média do poço 1 (`q_mean_1`) | Não medida | 0,0453013 | — | m³/h |
| Pressão de fundo do poço 2 (`P_fbhp_2`) | Medida | 0,00512847 | 0,0049988 | bar |
| Pressão na choke do poço 2 (`P_choke_2`) | Medida | 0,0198077 | 0,00501741 | bar |
| Vazão média do poço 2 (`q_mean_2`) | Não medida | 0,00589189 | — | m³/h |

Valores transcritos da saída MATLAB fornecida; o símbolo — indica que não há medição de vazão. Para todas as cinco pressões, nesta realização e nesta janela, o RMSE da estimativa interna foi maior que o da própria medição. Portanto, o ensaio **não mostra melhoria de precisão nas pressões medidas**; isso não determina, por si só, a precisão das vazões nem o desempenho em outros cenários. Os ruídos e o descasamento de modelo são hipotéticos.

Ao executar `etapa_7_FiltroKalman`, o MATLAB imprime os RMSEs de estimação dos oito estados e os RMSEs de medição das cinco pressões, grava a tabela em `outputs/kalman_rmse.csv` e os dados em `outputs/filtro_kalman.mat`. As Figuras 11, 11a e 11b são atualizadas pelo próprio script quando a exportação e a cópia são bem-sucedidas. Os títulos dos gráficos apresentam o RMSE de estimação; as métricas usam todas as amostras da janela, embora o desenho utilize uma seleção para clareza. Esses arquivos de resultados não foram fornecidos com a saída de terminal e não foram fabricados neste pacote.

O filtro possui oito estimativas internas, mas não recebe medições de vazão; valores de pressão estimados são mostrados apenas para diagnóstico. As medições, os ruídos e o descasamento do modelo são hipotéticos. Uma única realização não é validação estatística nem de campo; o período de 0,1 s também não resolve o modo mais rápido nas medições, como discutido na Seção 7.

---

## 10. Projeto de controlador por realimentação de estados

O projeto de controle foi desenvolvido sobre o modelo linear discreto, por alocação de polos. Foram examinados um **regulador por realimentação de estados** e uma realização aumentada com **ação integral**, tendo como saídas de interesse a pressão do *manifold* e a vazão de transporte:

```math
\hat{\mathbf{y}}_r=\mathbf{C}_r\hat{\mathbf{x}},
\qquad
\hat{\mathbf{y}}_r=\begin{bmatrix}
\hat p_{\mathrm{man}} & \hat q_{\mathrm{tr}}
\end{bmatrix}^{T}.
```

As cinco entradas manipuladas foram mantidas no projeto. Para isolar o efeito das leis de controle, os estados completos da simulação são utilizados na realimentação; o filtro de Kalman da Seção 9 **não foi conectado** às malhas apresentadas a seguir.

### 10.1. Regulador de estados

A lei de controle do regulador é

```math
\hat{\mathbf{u}}[k]=-\mathbf{K}_{\mathrm{reg}}
\hat{\mathbf{x}}[k]+\mathbf{d}_{u}[k],
```

em que $`\mathbf{d}_{u}`$ representa uma perturbação aditiva nas entradas. Na ausência dessa perturbação, a matriz de malha fechada é

```math
\mathbf{A}_{\mathrm{mf}}=\mathbf{A}_d-
\mathbf{B}_d\mathbf{K}_{\mathrm{reg}}.
```

O ganho foi obtido por alocação de polos discretos, usando $`z_i=e^{-a_iT_s}`$; a alocação por realimentação de estados em sistemas multivariáveis é discutida por Kautsky, Nichols e Van Dooren (1985). As taxas contínuas escolhidas para o ensaio foram **12, 10, 2, 0,8, 0,65, 0,5, 0,3 e 0,2 s⁻¹**. Com $`T_s=0,1`$ s, o maior módulo dos polos de malha fechada é aproximadamente **0,980199**, valor inferior à unidade. As taxas são parâmetros de projeto adotados para a simulação, não uma sintonia obtida de dados experimentais.

A condição inicial incluiu um desvio de **+0,5 bar** em $`p_{\mathrm{man}}`$, com os demais desvios de estado inicialmente nulos. A partir de **30 s**, foi acrescentada uma perturbação constante de **+0,2 Hz** na entrada de frequência da *booster*. A parte superior da Figura 12 apresenta as respostas das duas saídas reguladas.

No arquivo de resultados MATLAB fornecido, ao final da simulação de **300 s**, os desvios do regulador foram aproximadamente **−0,00513 bar** na pressão do manifold e **+0,08220 m³/h** na vazão de transporte. Esses valores são referentes à última amostra do ensaio, não a uma prova de erro estacionário exato. Eles ilustram que a estabilidade do regulador, por si só, não garante erro nulo diante de uma perturbação constante na entrada.

### 10.2. Sistema aumentado e ação integral

Para permitir o rastreamento das referências nas duas saídas, foram acrescentados dois estados integrais. Para evitar ambiguidade entre desvio e estimativa de Kalman, nesta subseção $`\Delta x`$ representa o **estado real do modelo em desvio**, $`\Delta u`$ a entrada em desvio e $`s`$ a integral do erro. Isso equivale aos símbolos com chapéu usados nas seções anteriores; não significa que o estimador esteja conectado ao controlador.

Com $`y_m=C_r\Delta x+d_y`$ e $`\dot{s}=r-y_m`$, a representação contínua aumentada é

```math
\frac{d}{dt}
\begin{bmatrix}
\Delta x \\
s
\end{bmatrix}
=
\begin{bmatrix}
A & 0 \\
-C_r & 0
\end{bmatrix}
\begin{bmatrix}
\Delta x \\
s
\end{bmatrix}
+
\begin{bmatrix}
B \\
0
\end{bmatrix}\Delta u
+
\begin{bmatrix}
0 \\
I
\end{bmatrix}(r-d_y).
```

Na equação, a primeira matriz de blocos é a matriz de estados aumentada, a segunda corresponde à entrada de controle e a terceira corresponde à referência menos o viés, conforme o código. O termo $`d_y`$ é o viés aditivo da medição. Os blocos nulos e a identidade têm dimensões compatíveis com oito estados, cinco entradas e duas saídas.

O sistema aumentado foi discretizado por ZOH, com o mesmo período da etapa 5, e o ganho foi recalculado por alocação de polos. A lei de controle resultante pode ser escrita na forma

```math
\Delta u[k]=-K_{aug}
\begin{bmatrix}
\Delta x[k] \\
s[k]
\end{bmatrix}
=-K_p\Delta x[k]+K_i s[k].
```

As taxas escolhidas para os dez polos aumentados foram **12, 10, 2, 0,9, 0,75, 0,6, 0,45, 0,3, 0,16 e 0,12 s⁻¹**. O maior módulo dos polos discretos calculados foi aproximadamente **0,988072**. A atualização do integrador utiliza a mesma discretização do sistema aumentado empregada no projeto. Essa formulação equivale a integrar continuamente a saída modelada ao longo de cada intervalo, com referência e viés constantes no intervalo. É uma hipótese idealizada: ela não é, em geral, idêntica a implementar um integrador digital que acumula apenas o erro medido nas amostras. Uma implementação puramente digital exigiria nova formulação e validação.

### 10.3. Respostas às referências e à perturbação

No ensaio com ação integral, a condição inicial de pressão foi a mesma do regulador. Aos **30 s**, foram aplicados degraus de referência de **+0,3 bar** em $`p_{\mathrm{man}}`$ e **+0,4 m³/h** em $`q_{\mathrm{tr}}`$. Aos **150 s**, introduziu-se um viés aditivo de **−0,05** nas medições das duas saídas, em suas respectivas unidades. As mudanças ocorrem nas amostras de 30 s e 150 s, respectivamente.

<p align="center">
  <img src="Latex/figuras/projeto_controlador_saidas.png" alt="Saídas do regulador e do sistema com ação integral para pressão do manifold e vazão de transporte" width="840">
</p>
<p align="center"><sub><strong>Figura 12.</strong> Respostas do regulador e do controlador com ação integral. No primeiro ensaio, a perturbação é aplicada à entrada; no segundo, é aplicado um viés às medições. Fonte: simulação em MATLAB do modelo linear.</sub></p>

Na realização apresentada, as saídas medidas aproximaram-se das referências antes da introdução do viés. Em **150 s**, o viés produziu uma mudança imediata nas medições, seguida de recuperação em direção aos valores de referência. Como a perturbação foi aplicada à **medição**, a eliminação do erro medido não implica eliminação do erro da saída física: com viés constante de −0,05, o desvio físico correspondente tende a ser 0,05 maior que o valor medido, em cada unidade respectiva.

Na execução MATLAB informada, os postos numéricos dos sistemas de projeto foram **8/8** para o regulador e **10/10** para o aumentado. Os raios espectrais em malha fechada foram **0,980198673** e **0,988071713**, respectivamente. Para o ensaio integral, o vetor de erro terminal entre referência e saída medida foi **−5,890 × 10⁻¹¹ bar** e **1,850 × 10⁻¹¹ m³/h**; é um resultado da simulação idealizada, não uma avaliação de erro físico de campo.

A tabela traz os picos dos módulos das ações de controle em desvio reportados no MATLAB. A Figura 13 mostra as ações da execução fornecida; os picos também foram conferidos com o arquivo de resultados salvo.

| Entrada | Pico absoluto em desvio | Unidade |
|:--|--:|:--|
| Frequência da booster | 10,4177 | Hz |
| Frequência da BCS do poço 1 | 3,3831 | Hz |
| Abertura da choke do poço 1 | 0,6712 | adimensional |
| Frequência da BCS do poço 2 | 8,7179 | Hz |
| Abertura da choke do poço 2 | 0,9685 | adimensional |

<p align="center">
  <img src="Latex/figuras/projeto_controlador_entradas.png" alt="Ações das cinco entradas manipuladas no controle com ação integral" width="840">
</p>
<p align="center"><sub><strong>Figura 13.</strong> Variações das cinco entradas manipuladas no ensaio com ação integral. Fonte: simulação em MATLAB do modelo linear.</sub></p>

As respostas foram obtidas sem saturação de atuadores, limites de taxa ou mecanismo de *anti-windup*. Na execução MATLAB, o código emitiu **aviso de que pelo menos uma abertura absoluta de válvula saiu do intervalo físico [0, 1]**. A análise posterior do vetor `alpha_abs` salvo mostrou que **as duas válvulas excederam 1 no instante inicial**: a abertura do poço 1 atingiu aproximadamente **1,4712** e a do poço 2, **1,7685**. São valores simulados sem saturação, incompatíveis com a faixa física de abertura. Assim, embora os polos estejam dentro do círculo unitário e o erro medido seja pequeno, o ensaio não demonstra viabilidade física. O controlador precisaria ser reprojetado ou avaliado com restrições antes de qualquer aplicação.

---

## 11. Considerações finais

O estudo permitiu caracterizar a dinâmica de um campo de produção de petróleo com dois poços operados por BCS, a partir de um modelo fenomenológico descrito por equações diferenciais-algébricas. Os resultados das simulações evidenciaram o **acoplamento hidráulico entre os poços** e a tendência de retorno ao equilíbrio após a retirada das perturbações.

A linearização em torno do ponto estacionário apresentou representatividade satisfatória na vizinhança da condição de operação, com diferenças mais perceptíveis para perturbações de maior amplitude. A análise dos autovalores e das trajetórias no espaço de estados indicou **estabilidade assintótica local**. As formas canônicas controlável, observável e de Jordan apresentaram diferentes organizações dos estados internos, mantendo a relação entrada–saída da realização selecionada. A comparação entre Euler e ZOH mostrou, ainda, a influência do método e do período de amostragem na representação discreta.

Na análise complementar do modelo discreto, o conjunto das cinco entradas apresentou posto numérico completo na matriz de controlabilidade. Uma sequência calculada por pseudoinversa conduziu os estados ao alvo escolhido no horizonte considerado. Para o conjunto hipotético de quatro medições da Seção 8, a matriz de observabilidade também apresentou posto completo; a Seção 9 utiliza outro conjunto, composto apenas por pressões. Esses resultados dizem respeito ao modelo e ao ponto de operação estudados e dependem da precisão numérica e das escalas adotadas.

O filtro de Kalman estima três vazões sem medi-las diretamente, a partir de cinco pressões hipotéticas. O ensaio considera uma diferença hipotética entre a dinâmica da planta e a do filtro; uma única realização executada no MATLAB não substitui uma avaliação estatística nem a validação em campo. No projeto por alocação de polos, as malhas do regulador e do controlador com ação integral apresentaram polos discretos de módulo inferior à unidade. O ensaio integral mostrou rastreamento das saídas medidas no cenário avaliado, com a ressalva de que a rejeição de um viés de medição não é equivalente à eliminação do erro da saída física.

**Limites do estudo:** a estabilidade é local; a estimação e o controle foram avaliados em simulação linear, com sensores, ruídos e parâmetros de projeto hipotéticos; não foram incluídas restrições de atuadores nem validação experimental. Os resultados numéricos identificados como MATLAB foram transcritos da saída de terminal fornecida e conferidos, quando disponíveis, com os arquivos de resultados; as figuras das etapas anteriores foram fornecidas em MATLAB, exceto as Figuras 11, 11a e 11b, identificadas como prévias independentes em Python até a execução da etapa 7. O aviso de abertura fora da faixa física limita a interpretação do controlador.

## 12. Arquivos, compilação e referência

### 12.1. Estrutura esperada do repositório

Este README foi preparado para ficar **na raiz do repositório**, com o projeto do relatório na pasta `Latex/`:

```text
Analises2_OilField/
├── README.md
├── matlab code/
│   ├── executar_tudo.m
│   ├── etapa_6_controlabilidade.m
│   ├── etapa_7_FiltroKalman.m
│   ├── etapa_8_projetodocontrolador.m
│   ├── LEIA_ME.md
│   ├── modelo/ e lib/
│   ├── figures/
│   └── outputs/
└── Latex/
    ├── main.tex
    ├── relatorio.pdf
    └── figuras/
        ├── 20226.2model.drawio.png
        ├── sistema_entradas.png
        ├── sistema_saidas.png
        ├── sistema_algebricas.png
        ├── comparacao.png
        ├── estabilidade.png
        ├── canonicas.png
        ├── discretizacao.png
        ├── discretizacao_transitorio_rapido.png
        ├── controlabilidade_estados.png
        ├── controlabilidade_entradas.png
        ├── kalman_vazoes.png
        ├── kalman_estados_medidos.png
        ├── kalman_erros.png
        ├── projeto_controlador_saidas.png
        └── projeto_controlador_entradas.png
```

As figuras estão referenciadas por caminhos relativos, para exibição no GitHub. A primeira foi limitada a 265 px de largura por ter formato vertical; os demais gráficos utilizam larguras proporcionais ao conteúdo do README.

### 12.2. Execução das análises em MATLAB

Extraia o ZIP preservando a estrutura e abra a pasta `matlab code` como pasta atual no MATLAB. O projeto requer CasADi para MATLAB, Control System Toolbox e Optimization Toolbox. Para executar as etapas na sequência:

```matlab
executar_tudo
```

As três etapas novas podem ser executadas separadamente, desde que `outputs/modelo_linear.mat` e `outputs/discretizacao.mat` estejam disponíveis e sejam compatíveis:

```matlab
etapa_6_controlabilidade
etapa_7_FiltroKalman
etapa_8_projetodocontrolador
```

Para recalcular a matriz linear e a discretização no seu ambiente, execute antes `etapa_2_linearizacao` e `etapa_5_discretizacao`. O arquivo `discretizacao.mat` incluído é o resultado MATLAB fornecido para esta execução; a etapa 5 o substitui ao ser executada novamente. Se a matriz linear for alterada, execute novamente a etapa 5 antes das etapas 6 a 8. Os scripts salvam as simulações em `outputs/` e as figuras em `figures/`. Nas etapas 5 a 8, quando a exportação é bem-sucedida e a pasta de destino existe, os PNGs usados no README também são copiados para `Latex/figuras/`.

As Figuras 8, 8a, 9, 10, 12 e 13 são os gráficos MATLAB fornecidos. As Figuras 11, 11a e 11b são inicialmente prévias independentes em Python, identificadas nas imagens; a etapa 7 as substitui pelos gráficos MATLAB ao ser executada. Os valores deste README não são atualizados automaticamente: confira-os sempre que executar novamente, em particular para o filtro estocástico e para a alocação de polos.

Os arquivos de resultados fornecidos permitiram conferir numericamente os valores de discretização, estimação e controle. Para atualizar a Figura 6 no README após uma nova execução, execute `etapa_3_estabilidade` e copie manualmente o PNG gerado de `figures/estabilidade/mapa_de_fase.png` para `../Latex/figuras/estabilidade.png`; a etapa 3 não faz essa cópia automaticamente. O PDF e a fonte LaTeX existentes foram preservados e não estão sincronizados com as seções e os resultados recentes deste README.

### 12.3. Compilação do relatório

Para gerar o PDF a partir de `main.tex`, utilize uma distribuição LaTeX com os pacotes necessários declarados no preâmbulo.

No **Overleaf**, importe o conteúdo da pasta `Latex/` para um projeto e compile `main.tex` com pdfLaTeX.

Localmente, a partir da raiz do repositório:

```bash
cd Latex
pdflatex main.tex
pdflatex main.tex
```

O resultado da compilação será `main.pdf`. O arquivo `relatorio.pdf` é a versão compilada já incluída no projeto.

> **Observação:** a pasta `Latex/` contém o relatório acadêmico e seus recursos gráficos. As simulações que produziram os resultados foram desenvolvidas em MATLAB; os arquivos LaTeX não substituem os arquivos do modelo e das simulações.

### 12.4. Referências

KALMAN, R. E. A new approach to linear filtering and prediction problems. *Journal of Basic Engineering*, v. 82, n. 1, p. 35–45, 1960. DOI: 10.1115/1.3662552.

KALMAN, R. E. Mathematical description of linear dynamical systems. *Journal of the Society for Industrial and Applied Mathematics, Series A: Control*, v. 1, n. 2, p. 152–192, 1963. DOI: 10.1137/0301010.

KAUTSKY, J.; NICHOLS, N. K.; VAN DOOREN, P. Robust pole assignment in linear state feedback. *International Journal of Control*, v. 41, n. 5, p. 1129–1155, 1985. DOI: 10.1080/0020718508961188.

RØNNING, R. *Automatic Start-up and Control of Artificially Lifted Wells*. 2011.

---

**Material acadêmico — Universidade Federal da Bahia (UFBA).**
