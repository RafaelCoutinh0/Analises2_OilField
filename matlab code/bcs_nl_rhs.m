function out = bcs_nl_rhs(acao, x, fBCS)
% BCS_NL_RHS - avalia o DAE nao linear do campo de 2 pocos no Simulink.
% Usa sym_dynamics() e CasADi ja presentes no projeto.
%
%   bcs_nl_rhs('init')              -> constroi funcoes CasADi (uma vez)
%   x0 = bcs_nl_rhs('xss')          -> estados estacionarios (8x1)
%   dx = bcs_nl_rhs('rhs',x,[f1;f2]) -> derivadas (8x1)
%   bcs_nl_rhs('reset')             -> limpa cache (recarrega em novo Run)
%
% Equacoes: dx = f(x,z,u); 0 = g(x,z,u).
% O vetor alg. z (4x1) e calculado por rootfinder Newton em cada avaliacao.
% As entradas absolutas sao u = [f_BP; p_topside; f1; alpha1; f2; alpha2].
%
% OBS: requer CasADi disponivel no path e dependencia da planta no projeto.

persistent F R x_ss z_ss u0 G

if nargin < 2, x = []; end
if nargin < 3, fBCS = []; end
out = [];

switch lower(acao)
    case 'reset'
        F = []; R = []; G = []; x_ss = []; z_ss = []; u0 = [];

    case 'init'
        if isempty(F)
            mdl = sym_dynamics();
            import casadi.*
            if mdl.nx ~= 8 || mdl.nz ~= 4 || mdl.nu ~= 6
                error('BCS:Dimensao', ...
                    'Esperado: 8 estados, 4 algebricas, 6 entradas (recebido %d/%d/%d).', ...
                    mdl.nx,mdl.nz,mdl.nu);
            end
            % Funcao de EDOs e restricoes algebricas (z na PRIMEIRA entrada).
            F = Function('bcs_f_simulink',{mdl.x,mdl.z,mdl.u},{mdl.f});
            G = Function('bcs_g_simulink',{mdl.z,mdl.x,mdl.u},{mdl.g});
            R = rootfinder('bcs_z_simulink','newton',G, ...
                struct('abstol',1e-10,'max_iter',40,'line_search',true));
            x_ss = double(mdl.x_ss(:));
            z_ss = double(mdl.z_ss(:));
            u0   = double(mdl.u0(:));

            % Checagem da solucao no ponto de operacao.
            zs = full(R(z_ss,x_ss,u0));
            residuo = full(G(zs,x_ss,u0));
            if any(~isfinite(zs)) || max(abs(residuo(:))) > 1e-5
                error('BCS:Algebricas', ...
                    'Falha ao resolver g(x,z,u)=0 no ponto estacionario.');
            end
            fprintf('Planta NL pronta: 8 EDOs + 4 algebricas, CasADi/Newton.\n');
        end

    case 'xss'
        if isempty(x_ss), bcs_nl_rhs('init'); end
        % A chamada recursiva nao compartilha atualizacoes persistentes?
        % Em MATLAB sim, elas sao persistentes na mesma funcao.
        out = x_ss(:);

    case 'rhs'
        if isempty(F), bcs_nl_rhs('init'); end
        validateattributes(x,{'double'},{'numel',8,'finite','real'});
        validateattributes(fBCS,{'double'},{'numel',2,'finite','real'});
        u = u0;
        u(3) = fBCS(1);  % f_BCS,1 (valor absoluto em Hz)
        u(5) = fBCS(2);  % f_BCS,2 (valor absoluto em Hz)
        % As outras entradas permanecem fixas no ponto estacionario.
        z = full(R(z_ss,x(:),u));
        out = full(F(x(:),z,u));
        out = double(out(:));
        if any(~isfinite(out)) || any(~isfinite(z(:)))
            error('BCS:Instabilidade', ...
                'Valor nao finito no DAE: cheque limite de frequencia e passo do solver.');
        end

    otherwise
        error('Acao desconhecida: %s',acao);
end
end
