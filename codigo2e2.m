% =========================================================================
% ETAPA 2: CÁLCULO DE DERIVADAS NUMÉRICAS Y ANALÍTICAS
% =========================================================================
clear; clc;

% 1. Vectores de datos experimentales
vec_frecuencias = [10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, ...
                   37.5, 40.0, 42.5, 45.0, 47.5, 50.0, 52.5, 55.0, 57.5, 60.0, 62.5, ...
                   65.0, 67.5, 70.0, 72.5, 75.0, 77.5, 80.0, 82.5, 85.0, 87.5, 90.0, ...
                   92.5, 95.0, 97.5, 100.0, 102.5, 105.0, 107.5];

vec_voltaje = [0.842, 0.911, 0.986, 1.062, 1.143, 1.227, 1.314, 1.401, 1.482, ...
               1.551, 1.216, 1.048, 0.866, 0.689, 0.521, 0.364, 0.223, 0.103, ...
               0.012, -0.041, -0.057, -0.034, 0.018, 0.096, 0.197, 0.318, 0.452, ...
               0.579, 0.700, 0.809, 0.611, 0.688, 0.756, 0.811, 0.856, 0.894, ...
               0.926, 0.954, 0.980, 1.004];

delta_f = 2.5; % Tamaño de paso uniforme

disp('======================================================');
disp(' REPORTE DE DERIVACIÓN NUMÉRICA Y ANALÍTICA');
disp('======================================================');

% -------------------------------------------------------------------------
% A. APROXIMACIONES POR DIFERENCIAS FINITAS CENTRADAS
% -------------------------------------------------------------------------
disp(' ');
disp('[1] MÉTODOS DE DIFERENCIAS CENTRADAS');
disp('------------------------------------------------------');

nodos_interiores = [40.0, 70.0, 100.0];

for k = 1:length(nodos_interiores)
    nodo_actual = nodos_interiores(k);
    pos_nodo = find(vec_frecuencias == nodo_actual); 
    
    % Aproximación de Segundo Orden O(h^2)
    derivada_central_o2 = (vec_voltaje(pos_nodo + 1) - vec_voltaje(pos_nodo - 1)) / (2 * delta_f);
    
    % Aproximación de Cuarto Orden O(h^4)
    termino_1 = -vec_voltaje(pos_nodo + 2);
    termino_2 = 8 * vec_voltaje(pos_nodo + 1);
    termino_3 = -8 * vec_voltaje(pos_nodo - 1);
    termino_4 = vec_voltaje(pos_nodo - 2);
    derivada_central_o4 = (termino_1 + termino_2 + termino_3 + termino_4) / (12 * delta_f);
    
    fprintf(' -> Evaluación en Frecuencia: %5.1f kHz\n', nodo_actual);
    fprintf('    Aprox. de Orden 2 [O(h^2)] : %8.4f V/kHz\n', derivada_central_o2);
    fprintf('    Aprox. de Orden 4 [O(h^4)] : %8.4f V/kHz\n\n', derivada_central_o4);
end

% -------------------------------------------------------------------------
% B. APROXIMACIONES POR DIFERENCIAS FINITAS PROGRESIVAS
% -------------------------------------------------------------------------
disp('[2] MÉTODOS DE DIFERENCIAS PROGRESIVAS (HACIA ADELANTE)');
disp('------------------------------------------------------');

nodo_inicial = 10.0;
pos_extremo = find(vec_frecuencias == nodo_inicial);

% Aproximación Progresiva de Segundo Orden O(h^2)
derivada_progresiva_o2 = (-3*vec_voltaje(pos_extremo) + ...
                           4*vec_voltaje(pos_extremo + 1) - ...
                           vec_voltaje(pos_extremo + 2)) / (2 * delta_f);

fprintf(' -> Evaluación en Frecuencia: %5.1f kHz (Frontera)\n', nodo_inicial);
fprintf('    Aprox. de Orden 2 [O(h^2)] : %8.4f V/kHz\n\n', derivada_progresiva_o2);

% -------------------------------------------------------------------------
% C. DERIVACIÓN EXACTA MEDIANTE MODELO DE SPLINE CÚBICO
% -------------------------------------------------------------------------
disp('[3] DIFERENCIACIÓN ANALÍTICA DE SPLINE CÚBICO');
disp('------------------------------------------------------');

% 1. Generación de la estructura del spline
modelo_spline_V = spline(vec_frecuencias, vec_voltaje);
[limites_tramos, coef_originales, num_tramos, orden_k, dimensiones] = unmkpp(modelo_spline_V);

% 2. Derivación analítica de los polinomios: ax^3+bx^2+cx+d -> 3ax^2+2bx+c
matriz_derivada = zeros(size(coef_originales, 1), 3);
matriz_derivada(:, 1) = 3 * coef_originales(:, 1);
matriz_derivada(:, 2) = 2 * coef_originales(:, 2);
matriz_derivada(:, 3) = coef_originales(:, 3);

% 3. Ensamblaje del nuevo spline derivado
spline_tasa_cambio = mkpp(limites_tramos, matriz_derivada);

% 4. Evaluación en los puntos solicitados
nodos_evaluacion = [10.0, 40.0, 70.0, 100.0];
resultados_derivacion_spline = ppval(spline_tasa_cambio, nodos_evaluacion);

for k = 1:length(nodos_evaluacion)
    fprintf(' -> Frecuencia: %5.1f kHz  |  Tasa de Cambio (dV/df): %8.4f V/kHz\n', ...
            nodos_evaluacion(k), resultados_derivacion_spline(k));
end
disp('======================================================');