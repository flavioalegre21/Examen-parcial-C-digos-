% =========================================================================
% PARTE B2: INTERPOLACIÓN MEDIANTE SPLINES CÚBICOS
% =========================================================================

% 1. Arreglo de mediciones experimentales
freq_exp = [100, 120, 145, 170, 200, 235, 270, 310, 355, 405, 460, 520, 585, ...
            655, 730, 810, 895, 985, 1080, 1180, 1290, 1410, 1540, 1680, 1830, ...
            1990, 2160, 2340, 2530, 2730];
            
imp_exp = [152.3, 149.1, 146.8, 144.9, 142.0, 139.5, 137.9, 136.1, 134.8, ...
           133.6, 132.7, 131.9, 131.4, 131.1, 130.9, 131.0, 131.3, 131.9, ...
           132.7, 133.8, 135.2, 136.9, 138.9, 141.1, 143.5, 146.1, 149.0, ...
           152.2, 155.6, 159.2];

% Vector de alta resolución para una curva fluida
freq_malla = linspace(min(freq_exp), max(freq_exp), 1500); 

% 2. Generación del Modelo Spline (Piecewise Polynomial)
% En lugar de calcular puntos directos, creamos la estructura matemática del spline
modelo_spline = spline(freq_exp, imp_exp);

% Evaluamos la estructura polinomial en la malla de frecuencias
Z_curva_spline = ppval(modelo_spline, freq_malla);

% 3. Representación Gráfica
figure('Name', 'Modelado con Spline Cúbico', 'Color', 'w');

% Puntos experimentales (Círculos con borde gris oscuro y relleno gris claro)
plot(freq_exp, imp_exp, 'LineStyle', 'none', 'Marker', 'o', ...
     'MarkerEdgeColor', [0.3 0.3 0.3], 'MarkerFaceColor', [0.7 0.7 0.7], ...
     'MarkerSize', 6, 'DisplayName', 'Mediciones de Laboratorio');
hold on;

% Curva continua del Spline Cúbico (Línea en color púrpura oscuro)
plot(freq_malla, Z_curva_spline, 'Color', [0.4 0.1 0.6], 'LineStyle', '-', ...
     'LineWidth', 2, 'DisplayName', 'Ajuste Spline Cúbico');

% Formato de la ventana
title('Modelado de Impedancia mediante Splines Cúbicos', 'FontWeight', 'bold', 'FontSize', 12);
xlabel('Frecuencia de Excitación f (Hz)', 'FontSize', 11);
ylabel('Magnitud de Impedancia |Z| (\Omega)', 'FontSize', 11);
legend('Location', 'northeast', 'FontSize', 10);
grid on; 
hold off;

% 4. Extracción de la predicción a 1000 Hz
f_objetivo = 1000;

% Reutilizamos la estructura matemática ya creada para evaluar el punto exacto
Z_predicha_spline = ppval(modelo_spline, f_objetivo);

% Despliegue de resultados en consola con formato técnico
fprintf('\n======================================================\n');
fprintf(' RESULTADOS DE INTERPOLACIÓN: SPLINE CÚBICO\n');
fprintf('======================================================\n');
fprintf(' -> Frecuencia de análisis  : %d Hz\n', f_objetivo);
fprintf(' -> Impedancia estimada |Z| : %.4f Ohmios\n\n', Z_predicha_spline);