
P = 1000;
beta = 0.1625;
gamma = 0.0625;

y0SIR = [999; 1; 0];

SIR = @(y, t) [-beta*y(1)*y(2)/P;
                beta*y(1)*y(2)/P - gamma*y(2);
                gamma*y(2)];

taSIR = [0,200]; %200 días
n = [100,200,400,800];
tE = cell(size(n));
yE = cell(size(n));
tR = cell(size(n));
yR = cell(size(n));

for i = 1:length(n)
    [tE{i}, yE{i}] = eulerex_vectorial(SIR, taSIR, y0SIR, n(i));
    [tR{i}, yR{i}] = RK4M(y0SIR, SIR, taSIR, n(i));
end

% Condiciones iniciales
S0 = y0SIR(1);
I0 = y0SIR(2);
R0 = y0SIR(3);

%% Resolución de las EDOs de manera "exacta"

%Resolución de R (numéricamente)

S_desde_R = @(R) S0 * exp(-beta/(P*gamma) * (R - R0));%para este caso se qeuda solo R (R0=0), pero lo dejamosa así para poder aplicarlo a otras situaciones reales
ecuacion_R = @(t, R) gamma * (P - S_desde_R(R) - R);


opciones = odeset('RelTol', 1e-11, 'AbsTol', 1e-12);
%RelTol = 1e-11 pide un control relativo estricto cuando R tiene un tamaño apreciable.
%AbsTol = 1e-12 controla especialmente los valores próximos a cero, algo relevante porque comenzáis con R(0)=0.
solRef = ode45(ecuacion_R, taSIR, R0, opciones);

tRef = linspace(taSIR(1), taSIR(2), 2001);
R_ref = deval(solRef, tRef);
S_ref = S_desde_R(R_ref);
I_ref = P - S_ref - R_ref;
yRef = [S_ref; I_ref; R_ref];

%% Comparación gráfica
nombres = {'Susceptibles S(t)', 'Infectivos I(t)','Retirados R(t)'};

colores = lines(numel(n));

figure
tiledlayout(3, 2)

for j = 1:3

    % Columna izquierda: Euler explícito
    nexttile
    plot(tRef, yRef(j,:), 'k--', ...
        'LineWidth', 1.8, 'DisplayName', 'Referencia')
    hold on

    for i = 1:length(n)
        plot(tE{i}, yE{i}(j,:), ...
            'Color', colores(i,:), ...
            'LineWidth', 1.2, ...
            'DisplayName', sprintf('N = %d', n(i)))
    end

    title(['Euler - ', nombres{j}])
    xlabel('Tiempo (días)')
    ylabel('Personas')
    legend('Location', 'best')
    grid on

    % Columna derecha: RK4
    nexttile
    plot(tRef, yRef(j,:), 'k--', ...
        'LineWidth', 1.8, 'DisplayName', 'Referencia')
    hold on

    for i = 1:length(n)
        plot(tR{i}, yR{i}(j,:), ...
            'Color', colores(i,:), ...
            'LineWidth', 1.2, ...
            'DisplayName', sprintf('N = %d', n(i)))
    end

    title(['RK4 - ', nombres{j}])
    xlabel('Tiempo (días)')
    ylabel('Personas')
    legend('Location', 'best')
    grid on

end

sgtitle('Modelo SIR: comparación con la referencia')

%% Cáluclo de los errores

format short e

errorE = cell(length(n));
errorRK = cell(length(n));
errorE_S = zeros (1,length(n));
errorE_I = zeros (1,length(n));
errorE_R = zeros (1,length(n));
errorRK_S = zeros (1,length(n));
errorRK_I = zeros (1,length(n));
errorRK_R = zeros (1,length(n));


for i = 1:numel(n)
     % Referencia en los tiempos de la malla i
    R_ref_i = deval(solRef, tE{i});
    S_ref_i = S_desde_R(R_ref_i);
    I_ref_i = P - S_ref_i - R_ref_i;

    y_ref_i = [S_ref_i; I_ref_i; R_ref_i];

    % Guardar la matriz de errores absolutos dentro de cada celda
    errorE{i} = abs(yE{i} - y_ref_i);
    errorRK{i} = abs(yR{i} - y_ref_i);

    %Cogemos el máximo de los errores absolutos para S,I,R
    errorE_S(i) = max(errorE{i}(1,:));   
    errorE_I(i) = max(errorE{i}(2,:));   
    errorE_R(i) = max(errorE{i}(3,:));  

    errorRK_S(i) = max(errorRK{i}(1,:));   
    errorRK_I(i) = max(errorRK{i}(2,:));   
    errorRK_R(i) = max(errorRK{i}(3,:));  
end

errorE_S
errorE_I  
errorE_R 

errorRK_S 
errorRK_I  
errorRK_R

%% Estimación del orden
pE_S = cell(size(n));
pE_I = cell(size(n));
pE_R = cell(size(n));

pRK_S = cell(size(n));
pRK_I = cell(size(n));
pRK_R = cell(size(n));

for i = 1:length(n)
    pE_S{i} = ordre_est_error(errorE_S);
    pE_I{i} = ordre_est_error(errorE_I);
    pE_R{i} = ordre_est_error(errorE_R);

    pRK_S{i} = ordre_est_error(errorRK_S);
    pRK_I{i} = ordre_est_error(errorRK_I);
    pRK_R{i} = ordre_est_error(errorRK_R);
end

pE_S
pE_I
pE_R

pRK_S
pRK_I
pRK_R
