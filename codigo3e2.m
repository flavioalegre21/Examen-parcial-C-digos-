% =========================================================================
% ETAPA 3: LOCALIZACIÓN DE RAÍCES (CRUCES POR CERO) Y BISECCIÓN
% =========================================================================
clear; clc;

% 1. Carga de los vectores experimentales
freq_medida = [10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, ...
               37.5, 40.0, 42.5, 45.0, 47.5, 50.0, 52.5, 55.0, 57.5, 60.0, 62.5, ...
               65.0, 67.5, 70.0, 72.5, 75.0, 77.5, 80.0, 82.5, 85.0, 87.5, 90.0, ...
               92.5, 95.0, 97.5, 100.0, 102.5, 105.0, 107.5];

voltaje_medido = [0.842, 0.911, 0.986, 1.062, 1.143, 1.227, 1.314, 1.401, 1.482, ...
                  1.551, 1.216, 1.048, 0.866, 0.689, 0.521, 0.364, 0.223, 0.103, ...
                  0.012, -0.041, -0.057, -0.034, 0.018, 0.096, 0.197, 0.318, 0.452, ...
                  0.579, 0.700, 0.809, 0.611, 0.688, 0.756, 0.811, 0.856, 0.894, ...
                  0.926, 0.954, 0.980, 1.004];

disp('======================================================');
disp(' IDENTIFICACIÓN DE INTERVALOS DE CRUCE');
disp('======================================================');

% 2. Detección Vectorizada de Cambios de Signo 
% Se multiplican los elementos adyacentes; si el resultado es negativo, el signo cambió.
% Esto elimina la necesidad de preasignar memoria o usar bucles 'for' lentos.
indices_cruce = find(voltaje_medido(1:end-1) .* voltaje_medido(2:end) < 0);

for j = 1:length(indices_cruce)
    idx = indices_cruce(j);
    fprintf(' -> Cruce detectado en el tramo: [%5.1f, %5.1f] kHz\n', ...
            freq_medida(idx), freq_medida(idx+1));
end

% 3. Configuración del modelo interpolante continuo
modelo_continuo_V = @(f_val) spline(freq_medida, voltaje_medido, f_val);

disp(' ');
disp('[1] SOLUCIÓN MEDIANTE ALGORITMO DE BISECCIÓN');
disp('------------------------------------------------------');

margen_error = 1e-6;
soluciones_biseccion = zeros(1, length(indices_cruce));

for k = 1:length(indices_cruce)
    lim_izq = freq_medida(indices_cruce(k));
    lim_der = freq_medida(indices_cruce(k)+1);
    ciclos = 0;

    % Bucle principal del método de bisección
    while abs(lim_der - lim_izq) > margen_error
        punto_medio = lim_izq + (lim_der - lim_izq) / 2; % Cálculo numéricamente estable
        
        if modelo_continuo_V(punto_medio) == 0
            break;
        elseif sign(modelo_continuo_V(lim_izq)) ~= sign(modelo_continuo_V(punto_medio))
            lim_der = punto_medio;
        else
            lim_izq = punto_medio;
        end
        ciclos = ciclos + 1;
    end
    
    soluciones_biseccion(k) = lim_izq + (lim_der - lim_izq) / 2;
    fprintf(' Raíz Estructurada %d : %8.4f kHz (Convergencia en %d pasos)\n', ...
            k, soluciones_biseccion(k), ciclos);
end

disp(' ');
disp('[2] REFINAMIENTO DE RAÍCES (MÉTODO HÍBRIDO)');
disp('------------------------------------------------------');

% 4. Validación cruzada con la función nativa fzero
for k = 1:length(indices_cruce)
    intervalo_busqueda = [freq_medida(indices_cruce(k)), freq_medida(indices_cruce(k)+1)];
    raiz_exacta = fzero(modelo_continuo_V, intervalo_busqueda);
    fprintf(' Raíz %d Optimizada  :  %8.4f kHz\n', k, raiz_exacta);
end
disp('======================================================');

% =========================================================================
% 5. DESPLIEGUE GRÁFICO DEL MODELO
% =========================================================================
malla_frecuencias = linspace(min(freq_medida), max(freq_medida), 1200);
curva_voltaje = modelo_continuo_V(malla_frecuencias);

figure('Name', 'Evaluación de Cruces por Cero', 'Color', 'w');
hold on;

% Trazo del Spline (Azul Eléctrico)
plot(malla_frecuencias, curva_voltaje, 'Color', [0 0.4 0.8], 'LineStyle', '-', ...
     'LineWidth', 1.8, 'DisplayName', 'Ajuste Spline Cúbico'); 

% Muestras experimentales (Diamantes grises)
plot(freq_medida, voltaje_medido, 'LineStyle', 'none', 'Marker', 'd', ...
     'MarkerEdgeColor', [0.4 0.4 0.4], 'MarkerFaceColor', [0.8 0.8 0.8], ...
     'MarkerSize', 5, 'DisplayName', 'Muestreo Experimental');

% Línea de Referencia Central (Cero)
yline(0, 'Color', [0.8 0.2 0.2], 'LineStyle', '-.', 'LineWidth', 1.5, ...
      'DisplayName', 'Línea Base (0 V)');

% Puntos de Intersección (Estrellas doradas resaltadas)
plot(soluciones_biseccion, zeros(1, length(soluciones_biseccion)), ...
     'LineStyle', 'none', 'Marker', 'p', 'MarkerEdgeColor', 'k', ...
     'MarkerFaceColor', [1 0.8 0], 'MarkerSize', 10, 'DisplayName', 'Ceros Detectados');

% Formato del Lienzo
title('Determinación de Raíces: Voltaje vs Frecuencia', 'FontWeight', 'bold', 'FontSize', 12);
xlabel('Frecuencia de Trabajo (kHz)', 'FontSize', 11);
ylabel('Amplitud de Voltaje (V)', 'FontSize', 11);
legend('Location', 'best', 'FontSize', 10);
grid on; 
hold off;