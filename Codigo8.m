% =========================================================================
% PARTE D: BÚSQUEDA DE RAÍCES Y ANÁLISIS DE UMBRAL (Z_th = 150)
% =========================================================================

% 1. Inicialización de datos y parámetros críticos
freq = [100, 120, 145, 170, 200, 235, 270, 310, 355, 405, 460, 520, 585, ...
        655, 730, 810, 895, 985, 1080, 1180, 1290, 1410, 1540, 1680, 1830, ...
        1990, 2160, 2340, 2530, 2730];
        
impedancia = [152.3, 149.1, 146.8, 144.9, 142.0, 139.5, 137.9, 136.1, 134.8, ...
              133.6, 132.7, 131.9, 131.4, 131.1, 130.9, 131.0, 131.3, 131.9, ...
              132.7, 133.8, 135.2, 136.9, 138.9, 141.1, 143.5, 146.1, 149.0, ...
              152.2, 155.6, 159.2];

umbral_critico = 150.0; 
tolerancia_error = 1e-6; 
limite_iteraciones = 100;

% 2. Generación del modelo polinomial segmentado y su derivada
modelo_spline = spline(freq, impedancia);
[nodos, coeficientes, ~, ~, ~] = unmkpp(modelo_spline);

% Derivación de los coeficientes (reducción de grado)
coefs_derivada = [3*coeficientes(:,1), 2*coeficientes(:,2), coeficientes(:,3)]; 
spline_derivado = mkpp(nodos, coefs_derivada); 

% 3. Declaración de Funciones Objetivo (Mapeo Anónimo)
F_x = @(x) ppval(modelo_spline, x) - umbral_critico;
dF_x = @(x) ppval(spline_derivado, x);

% =========================================================================
% SOLUCIÓN 1: MÉTODO CERRADO DE BISECCIÓN
% =========================================================================
fprintf('\n==========================================\n');
fprintf(' ALGORITMO 1: MÉTODO DE BISECCIÓN\n');
fprintf('==========================================\n');

% Matriz de intervalos [Límite Inferior, Límite Superior]
matriz_intervalos = [100, 120; 
                     2160, 2340]; 
raices_biseccion = zeros(1, 2); 

for i = 1:2
    x_izq = matriz_intervalos(i, 1); 
    x_der = matriz_intervalos(i, 2);
    contador_bis = 0;
    error_aprox = (x_der - x_izq) / 2;
    
    while error_aprox > tolerancia_error && contador_bis < limite_iteraciones
        x_mid = x_izq + (x_der - x_izq) / 2; % Cálculo de punto medio estable
        
        if F_x(x_mid) == 0
            break; 
        elseif F_x(x_izq) * F_x(x_mid) < 0 % Teorema de Bolzano
            x_der = x_mid; 
        else
            x_izq = x_mid; 
        end
        
        error_aprox = (x_der - x_izq) / 2;
        contador_bis = contador_bis + 1;
    end
    
    raices_biseccion(i) = x_izq + (x_der - x_izq) / 2;
    fprintf(' -> Raíz Local %d: %8.4f Hz (Convergencia en %d pasos)\n', i, raices_biseccion(i), contador_bis);
end

% =========================================================================
% SOLUCIÓN 2: MÉTODO ABIERTO DE NEWTON-RAPHSON
% =========================================================================
fprintf('\n==========================================\n');
fprintf(' ALGORITMO 2: NEWTON-RAPHSON\n');
fprintf('==========================================\n');

semillas_iniciales = [110, 2200]; 
raices_newton = zeros(1, 2);

for i = 1:2
    x_actual = semillas_iniciales(i);
    contador_nr = 0;
    error_nr = 1; % Inicialización de variable de control
    
    while error_nr > tolerancia_error && contador_nr < limite_iteraciones
        paso_ajuste = F_x(x_actual) / dF_x(x_actual);
        x_siguiente = x_actual - paso_ajuste;
        
        error_nr = abs(x_siguiente - x_actual);
        x_actual = x_siguiente;
        contador_nr = contador_nr + 1;
    end
    
    raices_newton(i) = x_actual;
    fprintf(' -> Raíz Local %d: %8.4f Hz (Convergencia en %d pasos)\n', i, raices_newton(i), contador_nr);
end

% =========================================================================
% ANÁLISIS DE SENSIBILIDAD EN ALTA FRECUENCIA
% =========================================================================
f_corte_superior = raices_newton(2); 
pendiente_en_raiz = dF_x(f_corte_superior); 
sensibilidad_espectral = 1 / pendiente_en_raiz; 

fprintf('\n==========================================\n');
fprintf(' PARÁMETROS DE SENSIBILIDAD ESPECTRAL\n');
fprintf('==========================================\n');
fprintf(' -> Frecuencia Frontera Evaluada : %.4f Hz\n', f_corte_superior);
fprintf(' -> Pendiente Matemática (d|Z|/df): %.5f Ohmios/Hz\n', pendiente_en_raiz);
fprintf(' -> Sensibilidad Física (df/d|Z|) : %.4f Hz/Ohmio\n\n', sensibilidad_espectral);

% =========================================================================
% REPRESENTACIÓN GRÁFICA DEL UMBRAL OPERATIVO
% =========================================================================
malla_fina = linspace(min(freq), max(freq), 1200);
Z_curva_continua = ppval(modelo_spline, malla_fina);

figure('Name', 'Caracterización de Banda Segura', 'Color', 'w');
hold on; 

% Línea de Umbral (Color Naranja Vibrante Punteado)
yline(umbral_critico, 'Color', [0.9 0.4 0.1], 'LineStyle', '--', ...
      'LineWidth', 1.8, 'DisplayName', 'Umbral de Tolerancia Z_{th} = 150 \Omega');

% Curva Spline (Color Azul Cobalto)
plot(malla_fina, Z_curva_continua, 'Color', [0 0.2 0.6], 'LineStyle', '-', ...
     'LineWidth', 1.8, 'DisplayName', 'Modelo de Impedancia (Spline)');

% Datos Experimentales
plot(freq, impedancia, 'LineStyle', 'none', 'Marker', 'o', ...
     'MarkerEdgeColor', [0.4 0.4 0.4], 'MarkerFaceColor', [0.7 0.7 0.7], ...
     'MarkerSize', 5, 'DisplayName', 'Muestras Analizadas');

% Frecuencias Límite Encontradas (Marcador en forma de Rombo / Diamante)
plot(raices_newton, [umbral_critico, umbral_critico], 'LineStyle', 'none', ...
     'Marker', 'd', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', [1 0.8 0], ...
     'MarkerSize', 8, 'DisplayName', 'Frecuencias de Corte');

title('Identificación Analítica de Límites Operativos', 'FontSize', 12, 'FontWeight', 'bold');
xlabel('Frecuencia de Excitación f (Hz)', 'FontSize', 11);
ylabel('Magnitud de Impedancia |Z| (\Omega)', 'FontSize', 11);
legend('Location', 'north', 'FontSize', 10);
ylim([120 162]); 
grid on; 
hold off;