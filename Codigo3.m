% =========================================================================
% MODELADO POLINOMIAL: INTERPOLACIÓN MEDIANTE LAGRANGE (NORMALIZADO)
% =========================================================================

% 1. Normalización del dominio al intervalo [-1, 1] 
% Esto es crucial para mantener la estabilidad numérica y evitar valores 'NaN'
limite_inf = min(freq); 
limite_sup = max(freq);

% Mapeo de las frecuencias originales y de la malla de alta resolución
f_norm = 2 * (freq - limite_inf) / (limite_sup - limite_inf) - 1;
malla_norm = 2 * (freq_malla - limite_inf) / (limite_sup - limite_inf) - 1;

% 2. Cálculo de los polinomios base de Lagrange y sumatoria final
Z_interpolada = zeros(1, length(malla_norm));

for k = 1:num_datos
    % Inicializamos el término base (Productoria L_k)
    Polinomio_Base = ones(1, length(malla_norm));
    
    for m = 1:num_datos
        % En lugar de 'if k ~= m', usamos 'continue' para saltar ese ciclo específico
        if k == m
            continue; 
        end
        
        % Construcción iterativa del factor fraccionario
        numerador = malla_norm - f_norm(m);
        denominador = f_norm(k) - f_norm(m);
        Polinomio_Base = Polinomio_Base .* (numerador ./ denominador);
    end
    
    % Ponderación por el valor real de la impedancia en el nodo 'k'
    Z_interpolada = Z_interpolada + impedancia(k) * Polinomio_Base;
end

% 3. Generación de la visualización gráfica
figure('Name', 'Evaluación de Lagrange', 'Color', 'w');

% Trazado de la curva interpoladora (Línea continua en azul oscuro)
plot(freq_malla, Z_interpolada, 'Color', [0 0.2 0.6], 'LineStyle', '-', 'LineWidth', 1.5);
hold on;

% Trazado de las mediciones experimentales (Círculos con relleno gris oscuro)
plot(freq, impedancia, 'LineStyle', 'none', 'Marker', 'o', ...
     'MarkerEdgeColor', 'k', 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerSize', 5);

% Configuración de etiquetas y formato
title('Polinomio Interpolador de Lagrange (Método de Lagrange)', 'FontWeight', 'bold');
xlabel('Frecuencia de Excitación (Hz)');
ylabel('Magnitud de Impedancia |Z| (\Omega)');
legend('Curva de Interpolación', 'Puntos Medidos', 'Location', 'northeast');

% Enfoque en el eje Y para revelar las oscilaciones (Fenómeno de Runge)
ylim([100 200]); 
grid on; 
hold off;