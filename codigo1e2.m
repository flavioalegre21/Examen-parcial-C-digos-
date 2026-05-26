% =========================================================================
% ESTIMACIÓN DE PARÁMETROS: MODELOS DE LAGRANGE Y SPLINES
% =========================================================================
clear; clc;

% 1. Vectores de mediciones de laboratorio
freq_hz = [10.0, 12.5, 15.0, 17.5, 20.0, 22.5, 25.0, 27.5, 30.0, 32.5, 35.0, ...
           37.5, 40.0, 42.5, 45.0, 47.5, 50.0, 52.5, 55.0, 57.5, 60.0, 62.5, ...
           65.0, 67.5, 70.0, 72.5, 75.0, 77.5, 80.0, 82.5, 85.0, 87.5, 90.0, ...
           92.5, 95.0, 97.5, 100.0, 102.5, 105.0, 107.5];

voltaje = [0.842, 0.911, 0.986, 1.062, 1.143, 1.227, 1.314, 1.401, 1.482, ...
           1.551, 1.216, 1.048, 0.866, 0.689, 0.521, 0.364, 0.223, 0.103, ...
           0.012, -0.041, -0.057, -0.034, 0.018, 0.096, 0.197, 0.318, 0.452, ...
           0.579, 0.700, 0.809, 0.611, 0.688, 0.756, 0.811, 0.856, 0.894, ...
           0.926, 0.954, 0.980, 1.004];

impedancia = [182.4, 178.9, 175.1, 171.0, 166.8, 162.7, 158.9, 155.4, 152.0, ...
              149.0, 146.1, 145.2, 145.8, 147.3, 149.9, 153.5, 158.0, 163.2, ...
              168.9, 174.8, 180.5, 186.2, 191.5, 196.2, 200.1, 203.1, 205.2, ...
              206.3, 206.1, 204.7, 198.0, 194.4, 190.9, 187.8, 185.1, 183.0, ...
              181.6, 180.8, 180.6, 180.9];

puntos_evaluacion = [41.0, 73.0];

disp('======================================================');
disp(' REPORTE DE INTERPOLACIÓN NUMÉRICA');
disp('======================================================');

% -------------------------------------------------------------------------
% SECCIÓN A: POLINOMIOS DE LAGRANGE (Vecindad Local)
% -------------------------------------------------------------------------
disp(' ');
disp('[1] MODELO DE LAGRANGE (Nodos Cercanos)');
disp('------------------------------------------------------');

for k = 1:length(puntos_evaluacion)
    f_objetivo = puntos_evaluacion(k);
    
    % Búsqueda y selección de los 3 nodos más cercanos
    vector_distancias = abs(freq_hz - f_objetivo);
    [~, pos_ordenadas] = sort(vector_distancias);
    indices_vecinos = sort(pos_ordenadas(1:3)); % Se ordenan para mantener la secuencia espacial
    
    f_local = freq_hz(indices_vecinos);
    v_local = voltaje(indices_vecinos);
    z_local = impedancia(indices_vecinos);
    
    % Construcción iterativa del polinomio base de Lagrange
    v_aprox = 0;
    z_aprox = 0;
    
    for i = 1:3
        termino_base = 1;
        for j = 1:3
            if i ~= j
                termino_base = termino_base * (f_objetivo - f_local(j)) / (f_local(i) - f_local(j));
            end
        end
        v_aprox = v_aprox + v_local(i) * termino_base;
        z_aprox = z_aprox + z_local(i) * termino_base;
    end
    
    % Despliegue de resultados parciales
    fprintf(' -> Frecuencia solicitada : %.1f kHz\n', f_objetivo);
    fprintf('    Subconjunto de nodos  : [%.1f, %.1f, %.1f] kHz\n', f_local);
    fprintf('    Voltaje calculado     : %.4f V\n', v_aprox);
    fprintf('    Impedancia calculada  : %.4f Ohmios\n\n', z_aprox);
end

% -------------------------------------------------------------------------
% SECCIÓN B: TRAZADORES CÚBICOS (Splines Naturales)
% -------------------------------------------------------------------------
disp('[2] MODELO GLOBAL: SPLINE CÚBICO');
disp('------------------------------------------------------');

% Aplicación de interp1 para interpolación segmentada
v_aprox_spline = interp1(freq_hz, voltaje, puntos_evaluacion, 'spline');
z_aprox_spline = interp1(freq_hz, impedancia, puntos_evaluacion, 'spline');

for k = 1:length(puntos_evaluacion)
    fprintf(' -> Frecuencia solicitada : %.1f kHz\n', puntos_evaluacion(k));
    fprintf('    Voltaje calculado     : %.4f V\n', v_aprox_spline(k));
    fprintf('    Impedancia calculada  : %.4f Ohmios\n\n', z_aprox_spline(k));
end