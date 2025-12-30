clc; clear; close all;
R = 22;           
L = 500e-6;       
C = 220e-6;       

% FUNCIÓN DE TRANSFERENCIA RLC 
num = 1;
den = [L*C  R*C  1];
G = tf(num, den);

disp('Funcion de transferencia del RLC:');
G

% POLOS Y CEROS DEL SISTEMA ORIGINAL
polos = pole(G);
ceros = zero(G);

disp('Polos del sistema original:');
disp(polos);

figure;
axis([-6 6 -6 6])
axis square
rlocus(G)
hold on
plot(real(polos), imag(polos), 'rx', ...
     'MarkerSize', 5, 'LineWidth', 2)
axis equal

% SELECCIÓN DEL POLO A CANCELAR 
[~, idx] = min(real(polos));
s1 = polos(idx);             % Polo a cancelar
polo_restante = polos(polos ~= s1);

%ESPECIFICACIONES
Mp  = 0.25;       
tss = 0.05;       

% CÁLCULO DE zeta Y wn
zeta = log(1/Mp) / sqrt(pi^2 + log(1/Mp)^2);
wn   = 4 / (zeta * tss);

fprintf('zeta = %.4f\n', zeta);
fprintf('wn   = %.2f rad/s\n', wn);

% POLO DESEADO
sigma = zeta * wn;
wd    = wn * sqrt(1 - zeta^2);
sd = -sigma + 1j*wd;

fprintf('Polo deseado sd = %.4f + j%.4f\n', real(sd), imag(sd));

% CONDICIÓN DE ÁNGULO 
m = (imag(sd) - imag(polo_restante)) / ...
    (real(sd) - real(polo_restante));

theta1 = 180 + atan(m) * 180/pi;   
theta4 = 180 - theta1;             % deficiencia de ángulo

fprintf('θ1 = %.4f grados\n', theta1);
fprintf('θ4 = %.4f grados\n', theta4);

% CÁLCULO DEL POLO DEL COMPENSADOR
x = real(sd) - imag(sd)/tan(theta4*pi/180);

% POLO Y CERO DEL COMPENSADOR
zc = real(s1);    % cero cancela polo lejano
pc = x;           % polo del compensador

fprintf('Cero del compensador zc = %.4f\n', zc);
fprintf('Polo del compensador pc = %.4f\n', pc);

%. COMPENSADOR SIN GANANCIA
Gc_sinK = tf([1 -zc], [1 -pc]);

%. CÁLCULO DE Kc 
mag = abs(evalfr(Gc_sinK * G, sd));
Kc = 1 / mag;

fprintf('Ganancia Kc = %.4f\n', Kc);

% COMPENSADOR
Gc = Kc * Gc_sinK;

disp('Compensador Gc(s):');
Gc

% SISTEMA COMPENSADO EN LAZO ABIERTO
G_ol = series(Gc, G);

% GRÁFICA DE POLOS Y CEROS 
figure;
pzmap(G_ol)
hold on
plot(real(sd), imag(sd), 'rx', 'MarkerSize', 10, 'LineWidth', 2)
title('Polos originales, polos deseados y compensador')

% LUGAR GEOMÉTRICO DE LAS RAÍCES 
figure;
rlocus(G_ol)
hold on
plot(real(sd), imag(sd), 'rx', 'MarkerSize', 10, 'LineWidth', 2)
title('Lugar Geometrico de las Raices - Sistema Compensado')


% S EN LAZO CERRADO
G_cl = feedback(G_ol, 1);

% RESPUESTA AL ESCALÓN 
figure;
step(G_cl)
grid on
title('Respuesta al escalon unitario - Sistema compensado')

% VERIFICACIÓN
info = stepinfo(G_cl);

fprintf('\n--- RESULTADOS FINALES ---\n');
fprintf('Mp obtenido = %.2f %%\n', info.Overshoot);
fprintf('tss obtenido = %.4f s\n', info.SettlingTime);
