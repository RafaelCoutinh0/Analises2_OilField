# Modelagem Dinâmica, Análise Estrutural, Estimação de Estados e Controle de um Sistema de Produção de Petróleo com Dois Poços Equipados com BCS

## Resumo

Este documento apresenta, em formato de artigo técnico-científico, o desenvolvimento completo da modelagem dinâmica, linearização em torno do ponto de operação, análise modal de estabilidade, representações canônicas, discretização temporal, avaliação de controlabilidade, estimação estocástica de estados via Filtro de Kalman discreto e síntese de leis de controle para uma unidade de produção equipada com dois poços assistidos por Bombeio Centrífugo Submerso (BCS) interligados a um *manifold* submarino e a uma bomba multifásica de transferência (*booster*). Todos os resultados numéricos são discutidos sob a ótica física do processo, mantendo unidades consistentes de pressão ($\text{bar}$), vazão volumétrica ($\text{m}^3/\text{h}$), frequência elétrica ($\text{Hz}$), abertura de válvula adimensional ($-$) e tempo ($\text{s}$).

---

## 1. Descrição Física e Formulação Não Linear do Processo

A planta de produção é representada por um sistema algébrico-diferencial (DAE) composto por $n = 8$ estados diferenciais, $n_z = 4$ variáveis algébricas e $6$ entradas físicas, das quais $m = 5$ são variáveis manipuladas e $1$ é fixada como condição de contorno (pressão de chegada *topside* mantida constante em $1{,}000\;\text{bar}$).

O vetor de estados diferenciais reúne pressões e vazões características do *manifold*, da linha de transferência e de cada um dos dois poços:

$$
x = \begin{bmatrix} P_{\text{man}} & q_{\text{tr}} & P_{\text{fbhp},1} & P_{\text{choke},1} & q_{\text{mean},1} & P_{\text{fbhp},2} & P_{\text{choke},2} & q_{\text{mean},2} \end{bmatrix}^{\top} \in \mathbb{R}^{8}
$$

em que $P_{\text{man}}$, $P_{\text{fbhp},i}$ e $P_{\text{choke},i}$ ($i \in \{1, 2\}$) são expressas em $\text{bar}$, enquanto $q_{\text{tr}}$ e $q_{\text{mean},i}$ são expressas em $\text{m}^3/\text{h}$. O vetor de variáveis manipuladas é dado por:

$$
u = \begin{bmatrix} f_{\text{BP}} & f_{\text{BCS},1} & \alpha_1 & f_{\text{BCS},2} & \alpha_2 \end{bmatrix}^{\top} \in \mathbb{R}^{5}
$$

reunindo a frequência da bomba *booster* ($f_{\text{BP}}$, em $\text{Hz}$), as frequências de rotação das bombas centrífugas submersas ($f_{\text{BCS},1}$ e $f_{\text{BCS},2}$, em $\text{Hz}$) e as frações de abertura das válvulas *choke* de produção ($\alpha_1$ e $\alpha_2$, adimensionais em $[0, 1]$).

De forma compacta, a dinâmica não linear obedece ao sistema semi-explícito:

$$
\dot{x}(t) = f\big(x(t), z(t), u(t)\big), \qquad 0 = g\big(x(t), z(t), u(t)\big)
$$

A decisão de preservar explicitamente as quatro equações algébricas durante a determinação do equilíbrio garante consistência termohidráulica exata entre quedas de pressão nas bombas, perdas por atrito nas tubulações e restrições nas válvulas *choke*. O ponto estacionário nominal obtido apresenta resíduo máximo de $5{,}428 \times 10^{-12}$, valor compatível com precisão numérica de máquina, validando a qualidade da condição de equilíbrio adotada:

| Grandeza | Símbolo | Valor Nominal | Unidade |
| :--- | :---: | :---: | :---: |
| Pressão no *manifold* | $P_{\text{man},ss}$ | $66{,}927791$ | $\text{bar}$ |
| Vazão na linha de transferência | $q_{\text{tr},ss}$ | $175{,}955681$ | $\text{m}^3/\text{h}$ |
| Pressão de fundo do poço 1 | $P_{\text{fbhp},1,ss}$ | $224{,}310925$ | $\text{bar}$ |
| Pressão a montante da *choke* 1 | $P_{\text{choke},1,ss}$ | $143{,}935057$ | $\text{bar}$ |
| Vazão média do poço 1 | $q_{\text{mean},1,ss}$ | $90{,}496134$ | $\text{m}^3/\text{h}$ |
| Pressão de fundo do poço 2 | $P_{\text{fbhp},2,ss}$ | $205{,}044948$ | $\text{bar}$ |
| Pressão a montante da *choke* 2 | $P_{\text{choke},2,ss}$ | $135{,}601867$ | $\text{bar}$ |
| Vazão média do poço 2 | $q_{\text{mean},2,ss}$ | $85{,}459547$ | $\text{m}^3/\text{h}$ |
| Frequência da bomba *booster* | $f_{\text{BP},ss}$ | $45{,}000000$ | $\text{Hz}$ |
| Frequência do BCS 1 | $f_{\text{BCS},1,ss}$ | $50{,}000000$ | $\text{Hz}$ |
| Abertura da *choke* 1 | $\alpha_{1,ss}$ | $0{,}800000$ | $-$ |
| Frequência do BCS 2 | $f_{\text{BCS},2,ss}$ | $50{,}000000$ | $\text{Hz}$ |
| Abertura da *choke* 2 | $\alpha_{2,ss}$ | $0{,}800000$ | $-$ |

As variáveis algébricas no equilíbrio convergiram para $z_{ss} = [189{,}8151,\; 76{,}7618,\; 168{,}6196,\; 82{,}5215]^{\top}$. Nos ensaios de pulso aplicados ao modelo não linear, observa-se imediatamente o sentido físico esperado: o aumento em $f_{\text{BP}}$ reduz levemente a pressão do *manifold* ($66{,}90813\;\text{bar}$) por succionar com maior intensidade o nó comum, enquanto elevações em $f_{\text{BCS},1}$, $\alpha_1$, $f_{\text{BCS},2}$ e $\alpha_2$ aumentam tanto $P_{\text{man}}$ (faixa de $66{,}93201$ a $66{,}93894\;\text{bar}$) quanto $q_{\text{tr}}$ (faixa de $175{,}95928$ a $175{,}96521\;\text{m}^3/\text{h}$).

---

## 2. Linearização por Redução de Schur e Validade Local

Definindo variáveis de desvio dimensional $\Delta x = x - x_{ss}$ e $\Delta u = u - u_{ss}$, a eliminação das perturbações algébricas $\Delta z = -(\partial g / \partial z)^{-1}\big((\partial g / \partial x)\Delta x + (\partial g / \partial u)\Delta u\big)$ conduz à representação em espaço de estados:

$$
\Delta \dot{x}(t) = A\,\Delta x(t) + B\,\Delta u(t), \qquad \Delta y(t) = C\,\Delta x(t) + D\,\Delta u(t)
$$

com $C = I_8$ e $D = 0_{8 \times 5}$ na etapa de caracterização completa dos estados. O condicionamento recíproco da jacobiana algébrica vale $0{,}2500$, demonstrando que o índice diferencial da formulação DAE é unitário e bem condicionado, sem risco de singularidade na eliminação algébrica.

A estrutura esparsa de $A$ revela claramente a física do acoplamento: os blocos internos dos poços 1 e 2 não interagem diretamente entre si, comunicando-se exclusivamente por meio da pressão comum do *manifold* ($P_{\text{man}}$), que recebe contribuições positivas de $P_{\text{choke},1}$ ($0{,}0096\;\text{s}^{-1}$) e $P_{\text{choke},2}$ ($0{,}0102\;\text{s}^{-1}$) e exerce contrapressão sobre ambos os poços ($0{,}2306\;\text{s}^{-1}$ e $0{,}2385\;\text{s}^{-1}$). A comparação entre o modelo linear e o não linear confirma excelente aderência para pequenas excursões em torno de $50\;\text{Hz}$ (erro máximo de $0{,}861709\;\text{bar}$ até $52\;\text{Hz}$), enquanto excursões amplas até $65\;\text{Hz}$ elevam o erro a $7{,}894995\;\text{bar}$ em decorrência das não linearidades quadráticas de perda de carga e das curvas características das bombas centrífugas. Essa constatação justifica manter o projeto de controle baseado no modelo linear focado em regulação e pequenos desvios operacionais.

---

## 3. Estabilidade Modal e Rigidez Temporal

Os oito autovalores da matriz contínua $A$ são estritamente reais e negativos:

$$
\lambda(A) = \{-203{,}1294,\; -148{,}9941,\; -2{,}4261,\; -0{,}4084,\; -0{,}3850,\; -0{,}0676,\; -0{,}0553,\; -0{,}0182\}\;\text{s}^{-1}
$$

Portanto, o ponto de operação é localmente assintoticamente estável e livre de oscilações naturais subamortecidas. Contudo, a razão de rigidez (*stiffness ratio*) entre o polo mais rápido e o mais lento atinge:

$$
\frac{|\lambda_{\max}|}{|\lambda_{\min}|} = \frac{203{,}1294}{0{,}0182} \approx 1{,}12 \times 10^{4}
$$

Essa separação de quatro ordens de grandeza tem origem física direta: a inércia hidráulica das colunas líquidas nos poços relaxa em frações de centésimo de segundo ($\tau \approx 4{,}9\;\text{ms}$ e $6{,}7\;\text{ms}$), enquanto a capacitância compressível de pressão no *manifold* e nos reservatórios evolui ao longo de dezenas de segundos ($\tau \approx 55\;\text{s}$). Essa propriedade orienta diretamente as decisões numéricas de discretização e escalonamento discutidas nas seções seguintes.

---

## 4. Formas Canônicas e Realizações Mínimas

A matriz de transferência multivariável possui $8 \times 5 = 40$ canais escalares. Tomando como canal representativo a resposta de $q_{\text{mean},1}$ frente a $f_{\text{BCS},1}$, observa-se que o poço 2 permanece dinamicamente quase desacoplado dessa excitação local, produzindo cancelamentos quase exatos de polos e zeros que reduzem a realização mínima da ordem $8$ para a ordem $6$.

As realizações canônicas controlável, observável e diagonal (de Jordan) exibem equivalência numérica rigorosa no domínio do tempo: o desvio máximo entre as saídas das formas controlável e observável é de $2{,}287 \times 10^{-14}$, e entre as formas controlável e de Jordan é de $1{,}306 \times 10^{-13}$. Isso confirma que eventuais discrepâncias em etapas posteriores não provêm de perda de informação na transformação de coordenadas.

---

## 5. Discretização Temporal: Euler Explícito versus Segurador de Ordem Zero (ZOH)

Na comparação preliminar entre aproximações discretas, o método de Euler explícito ($A_d = I + T_s A$) impõe o limite rígido de estabilidade $|1 + T_s \lambda_i| < 1$, forçando um passo extremamente pequeno de $T_s = 0{,}00787675\;\text{s}$ ($30\,470$ amostras em $240\;\text{s}$) apenas para impedir a divergência do polo em $-203{,}1294\;\text{s}^{-1}$, o qual é mapeado para $-0{,}6000$ no plano $z$.

Em contrapartida, a discretização exata por segurador de ordem zero (ZOH), definida por:

$$
A_d = e^{A T_s}, \qquad B_d = \left(\int_{0}^{T_s} e^{A \tau}\,d\tau\right) B
$$

preserva a estabilidade assintótica para qualquer $T_s > 0$, pois mapeia o semiplano esquerdo aberto no interior do círculo unitário ($|e^{\lambda_i T_s}| < 1$). A equivalência numérica entre a discretização ZOH e o cálculo direto da exponencial matricial atinge erro por passo de $5{,}605 \times 10^{-17}$. Com base nessa propriedade, optou-se por adotar $T_s = 0{,}50\;\text{s}$ nas etapas de análise estrutural, filtragem e controle: esse período é compatível com a taxa de atualização típica de supervisórios industriais, evita matrizes mal condicionadas por superamostragem e mantém dinâmica bem resolvida sobre os modos dominantes de pressão e vazão.

---

## 6. Análise de Controlabilidade em Espaço de Estados Discreto

A verificabilidade de alcance completo dos estados é avaliada pela matriz de controlabilidade de Kalman:

$$
\mathcal{C} = \begin{bmatrix} B & AB & A^2B & \cdots & A^{n-1}B \end{bmatrix} \in \mathbb{R}^{n \times (nm)}, \qquad n = 8,\; m = 5
$$

### 6.1 Decisão metodológica e efeito do condicionamento numérico

Quando $\mathcal{C}$ é avaliada diretamente sobre o par contínuo $(A, B)$ sem escalonamento prévio, o posto numérico aparente reduz-se a apenas $2$ em $8$. Esse resultado não indica incontrolabilidade física da planta, mas sim um artefato clássico de mau condicionamento: como $A$ contém autovalores de módulo superior a $200\;\text{s}^{-1}$ e $B$ reúne ganhos que variam entre $1{,}8961$ e $385{,}2165$, as potências sucessivas $A^k B$ amplificam as direções rápidas em mais de $10^{16}$ vezes, comprimindo os valores singulares associados aos modos lentos abaixo do limiar numérico de posto.

Ao migrar a avaliação para o modelo discreto ZOH com $T_s = 0{,}50\;\text{s}$, todos os autovalores passam a residir no interior do disco unitário, eliminando o crescimento explosivo das potências $A_d^k$. Os valores singulares de $\mathcal{C}_d$ situam-se entre $\sigma_{\min} = 3{,}091 \times 10^{-2}$ e $\sigma_{\max} = 4{,}062 \times 10^{1}$ (número de condição $\kappa(\mathcal{C}_d) \approx 1{,}31 \times 10^{3}$), comprovando de maneira inequívoca o **posto cheio $\operatorname{posto}(\mathcal{C}_d) = 8$**.

### 6.2 Controlabilidade por entrada individual e interpretação física

Avaliando a matriz de controlabilidade formada por apenas uma coluna de $B_d$ por vez, obtém-se exatamente o mesmo padrão estrutural em todos os atuadores:

| Entrada Manipulada | Unidade | Posto Individual | Posto Conjunto |
| :--- | :---: | :---: | :---: |
| Frequência da bomba *booster* ($f_{\text{BP}}$) | $\text{Hz}$ | $7 / 8$ | $8 / 8$ |
| Frequência do BCS 1 ($f_{\text{BCS},1}$) | $\text{Hz}$ | $7 / 8$ | $8 / 8$ |
| Abertura da válvula *choke* 1 ($\alpha_1$) | $-$ | $7 / 8$ | $8 / 8$ |
| Frequência do BCS 2 ($f_{\text{BCS},2}$) | $\text{Hz}$ | $7 / 8$ | $8 / 8$ |
| Abertura da válvula *choke* 2 ($\alpha_2$) | $-$ | $7 / 8$ | $8 / 8$ |

O déficit unitário ($7/8$) em cada canal isolado reflete a topologia em paralelo dos dois poços: nenhuma válvula ou bomba individual consegue impor de forma independente todas as combinações entre os modos internos dos dois ramos simultaneamente, mas a ação coordenada do conjunto de entradas restaura a controlabilidade plena do espaço de estados.

### 6.3 Validação construtiva de alcance em horizonte finito

Para confirmar a propriedade além do critério algébrico de posto, resolveu-se o problema de transferência de estado de energia mínima em horizonte finito $N = n = 8$, utilizando a matriz de alcançabilidade $\mathcal{R}_N = \begin{bmatrix} A_d^{N-1}B_d & A_d^{N-2}B_d & \cdots & B_d \end{bmatrix}$:

$$
U^{\star} = \mathcal{R}_N^{\dagger}\big(x_{\text{alvo}} - A_d^{N} x_0\big)
$$

Aplicando a sequência ótima $U^{\star}$ à dinâmica discreta, a norma euclidiana do erro terminal atingiu:

$$
\|x(N) - x_{\text{alvo}}\|_2 = 4{,}229 \times 10^{-15}
$$

confirmando, com precisão de máquina, que qualquer estado alvo na vizinhança do equilíbrio é efetivamente alcançável.

---

## 7. Observabilidade e Estimação de Estados via Filtro de Kalman Discreto

Em operação real de campos maduros, nem todas as variáveis internas — especialmente pressões intermediárias e vazões dinâmicas individuais — estão disponíveis com baixa incerteza e alta taxa de amostragem. A reconstrução do estado completo $\hat{x}_k \in \mathbb{R}^{8}$ é realizada em duas etapas: verificação de observabilidade e filtragem estocástica recursiva.

### 7.1 Observabilidade estrutural

A matriz de observabilidade discreta é definida por:

$$
\mathcal{O}_d = \begin{bmatrix} C_d^{\top} & (C_d A_d)^{\top} & \cdots & (C_d A_d^{n-1})^{\top} \end{bmatrix}^{\top}
$$

O posto numérico obtido foi $\operatorname{posto}(\mathcal{O}_d) = 8$, confirmando que o sistema é completamente observável e que os modos dinâmicos acoplados através do *manifold* deixam assinatura identificável nas saídas medidas.

### 7.2 Formulação recursiva e critérios de sintonia

Considerando ruído de processo $w_k \sim \mathcal{N}(0, Q)$ e ruído de medição $v_k \sim \mathcal{N}(0, R)$, bem como um leve descasamento paramétrico intencional na matriz dinâmica do estimador ($A_o = 1{,}01\,A_d$) para testar robustez frente a erros de modelagem, o Filtro de Kalman discreto alterna:

1. **Etapa de predição:**

   $$
   \hat{x}_{k|k-1} = A_o \hat{x}_{k-1|k-1} + B_o u_{k-1}, \qquad P_{k|k-1} = A_o P_{k-1|k-1} A_o^{\top} + Q
   $$
2. **Etapa de atualização (correção pela inovação):**

   $$
   K_k = P_{k|k-1} C_o^{\top}\big(C_o P_{k|k-1} C_o^{\top} + R\big)^{-1}
   $$

   $$
   \hat{x}_{k|k} = \hat{x}_{k|k-1} + K_k\big(y_k - C_o \hat{x}_{k|k-1}\big), \qquad P_{k|k} = (I_8 - K_k C_o) P_{k|k-1}
   $$

A escolha de covariâncias balanceadas ($Q = 0{,}1\,I_8$ e $R = 0{,}1\,I_8$) estabelece compromisso equilibrado entre rapidez de convergência frente ao erro inicial de estimação (e ao descasamento de $1\%$ em $A_o$) e atenuação do ruído estocástico de medição.

### 7.3 Análise quantitativa do desempenho de estimação

Descartando as nove primeiras amostras ($k < 10$), período dominado pela extinção do erro inicial arbitrário do observador, a raiz do erro quadrático médio (RMSE) nas duas variáveis principais de supervisão do *manifold* foi:

| Variável Estimada | Unidade | RMSE Pós-Transitório ($k \ge 10$) | Fração do Valor Nominal |
| :--- | :---: | :---: | :---: |
| Pressão no *manifold* ($P_{\text{man}}$) | $\text{bar}$ | $0{,}0288$ | $0{,}043\%$ |
| Vazão de transferência ($q_{\text{tr}}$) | $\text{m}^3/\text{h}$ | $0{,}0361$ | $0{,}021\%$ |

Os desvios residuais situam-se abaixo de cinco centésimos de ponto percentual em relação ao ponto de operação nominal, mesmo na presença simultânea de ruído de processo, ruído de sensor e erro multiplicativo no modelo interno do filtro.

---

## 8. Projeto do Controlador e Análise das Estratégias de Malha Fechada

A etapa final investiga o desempenho em malha fechada sob $T_s = 0{,}50\;\text{s}$, contrastando a regulação pura por realimentação de estados, o controle multivariável com ação integral sobre o sistema aumentado e a organização em cinco malhas PI associadas às cinco variáveis manipuladas da planta.

### 8.1 Regulador discreto versus sistema aumentado com ação integral

Na lei reguladora pura $u_k = -K x_k$, a dinâmica em malha fechada $x_{k+1} = (A_d - B_d K)x_k$ atinge raio espectral:

$$
\rho(A_d - B_d K) = \max_i |\lambda_i(A_d - B_d K)| = 0{,}9826 < 1
$$

assegurando estabilidade assintótica para perturbações impulsivas ou condições iniciais deslocadas da origem. Todavia, como o regulador proporcional de estados não possui memória de erro acumulado, mudanças permanentes de referência ou perturbações de carga constantes geram erro estacionário não nulo.

Para eliminar esse desvio em regime nas duas variáveis globais prioritárias ($y_{\text{reg}} = [P_{\text{man}},\; q_{\text{tr}}]^{\top}$), incorporou-se um vetor de estados integradores $\xi_{k+1} = \xi_k + (r_k - C_{\text{reg}} x_k)$, formando o sistema aumentado de ordem $8 + 2 = 10$:

$$
\begin{bmatrix} x_{k+1} \\ \xi_{k+1} \end{bmatrix} = \underbrace{\begin{bmatrix} A_d & 0 \\ -C_{\text{reg}} & I_2 \end{bmatrix}}_{A_{id}} \begin{bmatrix} x_k \\ \xi_k \end{bmatrix} + \underbrace{\begin{bmatrix} B_d \\ 0 \end{bmatrix}}_{B_{id}} u_k + \begin{bmatrix} 0 \\ I_2 \end{bmatrix} r_k
$$

A realimentação aumentada $u_k = -K_{pi}\begin{bmatrix} x_k^{\top} & \xi_k^{\top} \end{bmatrix}^{\top}$ reduziu o raio espectral de malha fechada para:

$$
\rho(A_{id} - B_{id} K_{pi}) = \max_i |\lambda_i(A_{id} - B_{id} K_{pi})| = 0{,}9772 < 1
$$

acelerando ligeiramente o modo dominante em relação ao regulador puro (constante de tempo discreta equivalente reduzida de $\approx 28{,}5\;\text{s}$ para $\approx 21{,}7\;\text{s}$ em $T_s = 0{,}50\;\text{s}$) e garantindo rejeição assintótica de perturbações em degrau:

| Regime Avaliado | Instante Discreto | Erro em $P_{\text{man}}$ ($\text{bar}$) | Erro em $q_{\text{tr}}$ ($\text{m}^3/\text{h}$) |
| :--- | :---: | :---: | :---: |
| Pré-perturbação | $k = 149$ ($74{,}5\;\text{s}$) | $+4{,}108 \times 10^{-6}$ | $+9{,}277 \times 10^{-7}$ |
| Pós-perturbação | $k = 200$ ($100{,}0\;\text{s}$) | $-6{,}278 \times 10^{-5}$ | $-2{,}208 \times 10^{-6}$ |

Os resíduos da ordem de $10^{-5}\;\text{bar}$ e $10^{-6}\;\text{m}^3/\text{h}$ comprovam o rastreamento exato da referência e a recuperação integral após a entrada de perturbação externa, sem necessidade de sobressinal agressivo nem esforço excessivo nos atuadores.

### 8.2 Interpretação da estrutura com cinco malhas PI por entrada manipulada

Enquanto o controlador aumentado acima atua de forma centralizada utilizando simultaneamente as cinco entradas ($m = 5$) para regular duas saídas globais ($P_{\text{man}}$ e $q_{\text{tr}}$), a arquitetura clássica descentralizada de campo emprega **cinco controladores proporcional-integrais (PI) escalares**, dedicando um canal de controle para cada variável manipulada disponível ($f_{\text{BP}}$, $f_{\text{BCS},1}$, $\alpha_1$, $f_{\text{BCS},2}$ e $\alpha_2$), com lei de controle:

$$
C_{\text{PI},j}(s) = K_{p,j} + \frac{K_{i,j}}{s}, \qquad j \in \{1, 2, 3, 4, 5\}
$$

Do ponto de vista de engenharia de processo, essa distinção explica claramente a complementaridade entre as duas abordagens:

1. **Independência operacional nas malhas PI locais:** cada atuador possui sintonia própria ($K_{p,j}, K_{i,j}$), facilitando operação manual/automática individual em caso de manutenção de um dos poços ou saturação de uma válvula *choke*, mas ficando sujeito às interações cruzadas transmitidas pelo *manifold*.
2. **Coordenação multivariável no controlador de espaço de estados aumentado:** por explorar toda a matriz $B_d \in \mathbb{R}^{8 \times 5}$ e o estado estimado $\hat{x}_k$ fornecido pelo Filtro de Kalman, a malha centralizada compensa antecipadamente o acoplamento entre os dois poços e a bomba *booster*, atingindo erro estacionário virtualmente nulo em ambas as variáveis de produção mesmo diante de perturbações acopladas.

---

## 9. Síntese dos Resultados e Conclusões

A sequência metodológica adotada estabelece uma cadeia consistente desde a física não linear até o controle discreto:

1. O equilíbrio DAE de $8$ estados e $4$ restrições algébricas apresenta consistência numérica elevada (resíduo de $5{,}428 \times 10^{-12}$) e dinâmica estável, porém fortemente rígida (razão de escalas temporais de $\approx 1{,}12 \times 10^{4}$).
2. A discretização exata por ZOH em $T_s = 0{,}50\;\text{s}$ supera a limitação de estabilidade do método de Euler explícito ($T_s = 0{,}00787675\;\text{s}$) e corrige o mau condicionamento numérico da matriz de controlabilidade contínua, revelando posto cheio ($8/8$) e erro de alcance terminal de $4{,}229 \times 10^{-15}$.
3. A planta é completamente observável ($8/8$) e o Filtro de Kalman discreto reconstrói os estados sob ruído e descasamento paramétrico com RMSE pós-transitório de $0{,}0288\;\text{bar}$ em $P_{\text{man}}$ e $0{,}0361\;\text{m}^3/\text{h}$ em $q_{\text{tr}}$.
4. A inclusão de ação integral sobre o modelo discreto aumentado garante estabilidade robusta (raio espectral de $0{,}9772$) e elimina o erro em regime permanente antes e após perturbações, complementando a visão descentralizada de cinco controladores PI associados aos cinco atuadores físicos da unidade.