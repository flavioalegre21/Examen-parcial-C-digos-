% =========================================================================
% PARTE C: DIFERENCIACIÓN ANALÍTICA DE SPLINES CÚBICOS
% =========================================================================

% 1. Definición de vectores experimentales de calibración
freq = [100, 120, 145, 170, 200, 235, 270, 310, 355, 405, 460, 520, 585, ...
        655, 730, 810, 895, 985, 1080, 1180, 1290, 1410, 1540, 1680, 1830, ...
        1990, 2160, 2340, 2530, 2730];
        
impedancia = [152.3, 149.1, 146.8, 144.9, 142.0, 139.5, 137.9, 136.1, 134.8, ...
              133.6, 132.7, 131.9, 131.4, 131.1, 130.9, 131.0, 131.3, 131.9, ...
              132.7, 133.8, 135.2, 136.9, 138.9, 141.1, 143.5, 146.1, 149.0, ...
              152.2, 155.6, 159.2];

% 2. Construcción y extracción de la estructura polinomial a trozos
spline_Z = spline(freq, impedancia);
[nodos, c_pol, num_tramos, k_orden, dimension] = unmkpp(spline_Z);

% 3. Deducción analítica de coeficientes para la primera derivada: [3a, 2b, c]
% Conservamos las propiedades del spline reduciendo el polinomio a grado 2
c_deriv1 = zeros(size(c_pol, 1), 3);
c_deriv1(:, 1) = 3 * c_pol(:, 1);
c_deriv1(:, 2) = 2 * c_pol(:, 2);
c_deriv1(:, 3) = c_pol(:, 3);
spline_d1 = mkpp(nodos, c_deriv1);

% 4. Deducción analítica de coeficientes para la segunda derivada: [6a, 2b]
% Reducción del polinomio a tramos de grado 1 (lineal) para evaluar concavidad
c_deriv2 = zeros(size(c_pol, 1), 2);
c_deriv2(:, 1) = 6 * c_pol(:, 1);
c_deriv2(:, 2) = 2 * c_pol(:, 2);
spline_d2 = mkpp(nodos, c_deriv2);

% 5. Evaluación espectral y representación gráfica
valores_d1 = ppval(spline_d1, freq);

figure('Name', 'Análisis de Derivadas', 'Color', 'w');

% Curva de la derivada (Línea continua verde esmeralda con marcadores cuadrados)
plot(freq, valores_d1, 'Color', [0 0.5 0.4], 'LineStyle', '-', ...
     'LineWidth', 1.5, 'Marker', 's', 'MarkerFaceColor', [0 0.5 0.4], 'MarkerSize', 5);
hold on;

% Línea de referencia horizontal para el cambio de signo
yline(0, 'k--', 'LineWidth', 1.2, 'Label', 'Eje de Transición (d|Z|/df = 0)');

% 6. Búsqueda numérica del punto crítico (Mínimo estable)
funcion_raiz = @(f_val) ppval(spline_d1, f_val);
f_critica = fzero(funcion_raiz, 800); % Búsqueda focalizada cerca del valle (800 Hz)

val_d1_critica = ppval(spline_d1, f_critica);
val_d2_critica = ppval(spline_d2, f_critica);

% Destacar la ubicación exacta del mínimo en la gráfica (Círculo azul nítido)
plot(f_critica, val_d1_critica, 'Marker', 'o', 'MarkerEdgeColor', 'b', ...
     'MarkerFaceColor', 'b', 'MarkerSize', 8);

% Detalles estéticos del lienzo
title('Comportamiento de la Primera Derivada d|Z|/df', 'FontWeight', 'bold', 'FontSize', 12);
xlabel('Frecuencia de Excitación f (Hz)', 'FontSize', 11);
ylabel('Tasa de Cambio d|Z|/df (\Omega/Hz)', 'FontSize', 11);
grid on; 
hold off;

% 7. Despliegue técnico de resultados en consola
fprintf('\n======================================================\n');
fprintf(' REPORTES DEL ANÁLISIS CRÍTICO DE DERIVACIÓN\n');
fprintf('======================================================\n');
fprintf(' -> Frecuencia del mínimo localizado : %.4f Hz\n', f_critica);
fprintf(' -> Valor de la pendiente (d1)       : %.4e Ohmios/Hz\n', val_d1_critica);
fprintf(' -> Valor de la concavidad (d2)      : %.4e Ohmios/Hz^2\n', val_d2_critica);
fprintf('======================================================\n\n');