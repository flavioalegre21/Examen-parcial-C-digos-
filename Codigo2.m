% =========================================================================
% MODELADO POLINOMIAL GLOBAL: MÉTODO DE VANDERMONDE (MATRICIAL)
% =========================================================================

% 1. Inicialización de datos experimentales
freq = [100, 120, 145, 170, 200, 235, 270, 310, 355, 405, 460, 520, 585, ...
        655, 730, 810, 895, 985, 1080, 1180, 1290, 1410, 1540, 1680, 1830, ...
        1990, 2160, 2340, 2530, 2730];

impedancia = [152.3, 149.1, 146.8, 144.9, 142.0, 139.5, 137.9, 136.1, 134.8, ...
              133.6, 132.7, 131.9, 131.4, 131.1, 130.9, 131.0, 131.3, 131.9, ...
              132.7, 133.8, 135.2, 136.9, 138.9, 141.1, 143.5, 146.1, 149.0, ...
              152.2, 155.6, 159.2];

num_datos = length(freq);
freq_malla = linspace(min(freq), max(freq), 1200); % Resolución aumentada para mayor suavidad

% 2. Generación de la Matriz del Sistema (Vandermonde)
% Utilizamos vectorización por filas en lugar de un doble bucle 'for'
Matriz_V = zeros(num_datos, num_datos);
for k = 1:num_datos
    Matriz_V(k, :) = freq(k) .^ ((num_datos - 1):-1:0);
end

% 3. Resolución del sistema lineal para obtener coeficientes
% Nota: Es normal que MATLAB muestre un 'Warning' por matriz mal condicionada
coef_polinomio = Matriz_V \ impedancia'; 

% 4. Evaluación del polinomio en la malla de alta resolución
% Usamos polyval en lugar de un bucle iterativo para evaluar todo el vector
Z_estimada = polyval(coef_polinomio, freq_malla);

% 5. Visualización gráfica
figure('Name', 'Evaluación de Método Matricial', 'Color', 'w');

% Trazar la curva del polinomio (Color rojo oscuro)
plot(freq_malla, Z_estimada, 'Color', [0.1 0 0], 'LineStyle', '-', 'LineWidth', 1.5);
hold on;

% Trazar los puntos de datos experimentales (Cuadrados con relleno azul)
plot(freq, impedancia, 'LineStyle', 'none', 'Marker', 's', ...
     'MarkerEdgeColor', 'k', 'MarkerFaceColor', [0.3 0.6 1], 'MarkerSize', 5);

% Formato general de la figura
title('Método Matricial', 'FontWeight', 'bold');
xlabel('Frecuencia de Excitación (Hz)');
ylabel('Magnitud de Impedancia |Z| (\Omega)');
legend('Curva Polinomial', 'Datos Experimentales', 'Location', 'northeast');
grid on;
hold off;