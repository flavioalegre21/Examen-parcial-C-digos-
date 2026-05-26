% =========================================================================
% PARTE B1: INTERPOLACIÓN POLINOMIAL ESCALONADA (GRADOS 5, 10, 15)
% =========================================================================

% 1. Inicialización del conjunto de datos
freq_exp = [100, 120, 145, 170, 200, 235, 270, 310, 355, 405, 460, 520, 585, ...
            655, 730, 810, 895, 985, 1080, 1180, 1290, 1410, 1540, 1680, 1830, ...
            1990, 2160, 2340, 2530, 2730];
            
imp_exp = [152.3, 149.1, 146.8, 144.9, 142.0, 139.5, 137.9, 136.1, 134.8, ...
           133.6, 132.7, 131.9, 131.4, 131.1, 130.9, 131.0, 131.3, 131.9, ...
           132.7, 133.8, 135.2, 136.9, 138.9, 141.1, 143.5, 146.1, 149.0, ...
           152.2, 155.6, 159.2];

total_mediciones = length(freq_exp);
freq_malla = linspace(min(freq_exp), max(freq_exp), 1200); % Malla de alta resolución

% 2. Configuración de los escenarios de interpolación
lista_grados = [5, 10, 15];
% Paleta de colores RGB: Naranja oscuro, Azul clásico, Verde oliva
paleta_colores = {[0.85 0.32 0.09], [0 0.44 0.74], [0.46 0.67 0.18]}; 
etiquetas = {'Polinomio Grado 5', 'Polinomio Grado 10', 'Polinomio Grado 15'};

% 3. Bucle principal de evaluación por cada grado
for idx = 1:length(lista_grados)
    grado_actual = lista_grados(idx);
    cantidad_nodos = grado_actual + 1; 
    
    % Selección de nodos uniformemente distribuidos en el arreglo
    indices_sel = round(linspace(1, total_mediciones, cantidad_nodos));
    freq_nodos = freq_exp(indices_sel);
    imp_nodos = imp_exp(indices_sel);
    
    % Construcción del modelo de Lagrange para el subconjunto de nodos
    Z_estimada = zeros(1, length(freq_malla));
    for k = 1:cantidad_nodos
        Termino_Base = ones(1, length(freq_malla));
        for m = 1:cantidad_nodos
            if k == m
                continue; % Saltar la iteración cuando los índices coinciden
            end
            factor = (freq_malla - freq_nodos(m)) ./ (freq_nodos(k) - freq_nodos(m));
            Termino_Base = Termino_Base .* factor; 
        end
        Z_estimada = Z_estimada + imp_nodos(k) * Termino_Base; 
    end
    
    % 4. Generación de las ventanas gráficas
    % Asigna un título único a la ventana según el grado evaluado
    figure('Name', sprintf('Evaluación de %s', etiquetas{idx}), 'Color', 'w');
    
    % Gráfica de todas las mediciones (Puntos atenuados en gris)
    plot(freq_exp, imp_exp, 'LineStyle', 'none', 'Marker', 'o', ...
         'MarkerEdgeColor', [0.7 0.7 0.7], 'MarkerFaceColor', [0.85 0.85 0.85], ...
         'MarkerSize', 5, 'DisplayName', 'Histórico de Mediciones'); 
    hold on;
    
    % Gráfica de los nodos específicos usados (Estrellas resaltadas)
    color_grafico = paleta_colores{idx};
    plot(freq_nodos, imp_nodos, 'LineStyle', 'none', 'Marker', 'p', ...
         'MarkerEdgeColor', color_grafico, 'MarkerFaceColor', color_grafico, ...
         'MarkerSize', 9, 'DisplayName', 'Nodos de Interpolación');
    
    % Gráfica de la curva interpoladora continua
    plot(freq_malla, Z_estimada, 'LineStyle', '-', 'LineWidth', 1.8, ...
         'Color', color_grafico, 'DisplayName', etiquetas{idx});
    
    % Formato general del lienzo
    title(sprintf('Ajuste de Lagrange: %s', etiquetas{idx}), 'FontWeight', 'bold', 'FontSize', 11);
    xlabel('Frecuencia de Excitación f (Hz)');
    ylabel('Magnitud de Impedancia |Z| (\Omega)');
    legend('Location', 'northeast', 'FontSize', 9);
    
    % Límite del eje Y para mantener consistencia visual
    ylim([125 165]); 
    grid on; 
    hold off;
end