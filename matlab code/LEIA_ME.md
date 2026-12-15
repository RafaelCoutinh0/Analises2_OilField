# Execução MATLAB: etapas 1 a 8

O README da raiz apresenta o modelo, as equações e as novas análises. Esta nota reúne as instruções de execução.

## Dependências

- MATLAB com Control System Toolbox (`ss`, `c2d`, `ctrb`, `obsv`, `place`) e Optimization Toolbox (`fsolve`).
- CasADi para MATLAB, compatível com o sistema operacional e com o solver IDAS. Adicione-o ao caminho do MATLAB ou defina `CASADI_MATLAB_PATH`.
- Extraia o pacote completo e mantenha `modelo/` e `lib/` na estrutura original.

Abra a pasta `matlab code` como pasta atual. Para recalcular todas as etapas:

```matlab
executar_tudo
```

A etapa 2 recalcula `outputs/modelo_linear.mat`, e a etapa 5 gera `outputs/discretizacao.mat`. As etapas 6 a 8 carregam esse Ts e as matrizes ZOH, verificando sua compatibilidade com o modelo. Se a discretização estiver ausente ou desatualizada, execute `etapa_5_discretizacao` antes de continuar. Para testar as etapas novas usando os dois arquivos já presentes:

```matlab
etapa_6_controlabilidade
etapa_7_FiltroKalman
etapa_8_projetodocontrolador
```

O antigo nome `atapa_8_projetodocontrolador` continua como wrapper de compatibilidade. Os arquivos `.mat` de saída são gerados no seu MATLAB. Os PNGs novos são gravados em `figures/` e copiados para `../Latex/figuras/` para o README da raiz.

## O que muda

- Etapa 6: testes de postos e valores singulares para controlabilidade e observabilidade; sequência finita MIMO por pseudoinversa ponderada.
- Etapa 7: simulação de 500 s, cinco pressões de estado medidas e três vazões estimadas; imprime RMSE das vazões. O filtro mantém oito estados internamente.
- Etapa 8: alocação de polos, não LQR, para um regulador e para sistema aumentado com duas integrais. A simulação do integrador utiliza o mesmo modelo aumentado ZOH usado no projeto.
- O Ts de controle padrão é 0,1 s (exemplo configurável na etapa 5). Euler usa subpassos h independentes, calculados por estabilidade e resolução modal. O ZOH e as etapas 6 a 8 usam Ts. Não é uma recomendação para instalação real.
- A discretização de Qc do filtro usa subintervalos para evitar erro numérico para períodos maiores. O antigo 0,5 s é apenas referência da hipótese de ruído, não o Ts atual.
- O discretizacao.mat incluído é validado contra o modelo linear carregado; execute novamente a etapa 5 caso necessário.
- A figura do estimador é uma prévia Python; ao executar a etapa 7, ela é substituída pelo gráfico MATLAB. As demais figuras foram fornecidas pelo usuário. As sequências aleatórias diferem entre Python e MATLAB.

O MATLAB/CasADi não foi executado no ambiente de preparação. A validação independente não substitui a execução local. O relatório PDF e o fonte LaTeX antigos foram preservados; o README da raiz é que contém as novas seções.
