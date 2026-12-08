# EXP 3B: IIR-CHEBYSHEV-FITER-DESIGN

## AIM: 

 To design an IIR Chebyshev filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 


~~~

clc;
clear;
clf;

// CHEBYSHEV TYPE-I DIGITAL IIR LOW PASS FILTER
// BILINEAR TRANSFORMATION

T = 1;

// MODIFIED INPUT VALUES
Ap = 1;
As = 25;
Wp = 0.5;
Ws = 1.2;

// PREWARPING
Omega_p = (2/T)*tan(Wp/2);
Omega_s = (2/T)*tan(Ws/2);

disp("PREWARPED FREQUENCIES");
disp(Omega_p);
disp(Omega_s);

// CHEBYSHEV PARAMETERS
epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh(sqrt((10^(As/10)-1)/(10^(Ap/10)-1))) / acosh(Omega_s/Omega_p);

N = ceil(N_real);

disp("Calculated filter order");
disp(N_real);

disp("Required filter order");
disp(N);

disp("Epsilon");
disp(epsilon);

// NORMALIZED CHEBYSHEV POLES
mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N
    theta = %pi*(2*k-1)/(2*N);

    sigma = -sinh(mu)*sin(theta);
    omega = cosh(mu)*cos(theta);

    pk = sigma + %i*omega;
    p = [p pk];
end

// ANALOG POLES
p_analog = Omega_p*p;

disp("ANALOG POLES");
disp(p_analog);

// BILINEAR TRANSFORMATION
z_poles = [];

for k = 1:N
    pk = p_analog(k);
    zk = (1+pk*T/2)/(1-pk*T/2);
    z_poles = [z_poles zk];
end

// DIGITAL ZEROS
z_zeros = -ones(1,N);

// TRANSFER FUNCTION
num = poly(z_zeros,"z","roots");
den = poly(z_poles,"z","roots");

// NORMALIZE GAIN
num_at_1 = horner(num,1);
den_at_1 = horner(den,1);

gain = den_at_1/num_at_1;
num = gain*num;

// DISPLAY
disp("DIGITAL TRANSFER FUNCTION");

disp("Numerator B(z)");
disp(real(coeff(num)));

disp("Denominator A(z)");
disp(real(coeff(den)));

// FREQUENCY RESPONSE
w = linspace(0,%pi,1000);
H = zeros(1,length(w));

for i = 1:length(w)
    zz = exp(%i*w(i));

    numerator = horner(num,zz);
    denominator = horner(den,zz);

    H(i) = numerator/denominator;
end

// MAGNITUDE RESPONSE
HdB = 20*log10(abs(H)+1d-12);

// PLOT
scf(1);
plot(w,HdB);

xlabel("Digital Frequency (rad/sample)");
ylabel("Magnitude (dB)");
title("Chebyshev Type-I Digital IIR Low Pass Filter");

xgrid();

~~~


## PROGRAM (HPF): 
~~~
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR HIGH PASS FILTER // USING BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): ");

Wp = input("Enter digital passband frequency Wp (rad/sample): "); Ws = input("Enter digital stopband frequency Ws (rad/sample): ");
// PREWARPING
Omega_p = (2/T)*tan(Wp/2);
Omega_s = (2/T)*tan(Ws/2);
N_real = acosh(sqrt((10^(As/10)-1)/(10^(Ap/10)-1))) / acosh(Omega_p/Omega_s);

N = ceil(N_real);

z_zeros = ones(1,N);
// PREWARPING


// ---------------------------------------------------------- // INPUT CHECK // ----------------------------------------------------------

if Ap <= 0 then error("Ap must be greater than zero"); end

if As <= Ap then error("As must be greater than Ap"); end

if Ws >= Wp then error("For high pass: Ws must be less than Wp"); end

if Ws <= 0 | Wp >= %pi then error("Frequencies must satisfy 0 < Ws < Wp < pi"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p = (2/T).*tan(Wp/2); 
Omega_s = (2/T).*tan(Ws/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p = %f rad/sec\n",Omega_p); mprintf("Omega_s = %f rad/sec\n",Omega_s);

// ---------------------------------------------------------- // CHEBYSHEV PARAMETERS // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh( sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) )/ acosh(Omega_p/Omega_s);

N = ceil(N_real);

disp(" "); disp("========== FILTER ORDER ==========");

mprintf("Calculated order = %f\n",N_real); mprintf("Required order N = %d\n",N);

mprintf("Epsilon = %f\n",epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // HIGH PASS TRANSFORMATION // // Analog LP -> HP // // s -> Omega_p / s // // New poles = Omega_p / old poles // Zero locations = 0 // ----------------------------------------------------------

p_hp = [];

for k = 1:N p_hp = [p_hp Omega_p/p(k)]; end

z_hp = zeros(1,N);

// ---------------------------------------------------------- // BILINEAR TRANSFORMATION // // z = (1 + pT/2)/(1 - pT/2) // ----------------------------------------------------------

z_poles = [];

for k = 1:N

zk = (1+p_hp(k)*T/2)/(1-p_hp(k)*T/2);

z_poles = [z_poles zk];
end

// Analog zeros at s = 0 become z = 1 z_zeros = ones(1,N);

// ---------------------------------------------------------- // FORM DIGITAL POLYNOMIALS // ----------------------------------------------------------

num = poly(z_zeros,"x","roots"); den = poly(z_poles,"x","roots");

// ---------------------------------------------------------- // NORMALIZE HIGH-PASS GAIN // H(-1) = 1 // ----------------------------------------------------------

num_at_minus1 = horner(num,-1); den_at_minus1 = horner(den,-1);

gain = den_at_minus1/num_at_minus1;

num = gain*num;

// ---------------------------------------------------------- // COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

b = b/a(1); a = a/a(1);

// ---------------------------------------------------------- // DISPLAY // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL HIGH PASS FILTER ==========");

disp("Numerator B(z) = "); disp(num);

disp("Denominator A(z) = "); disp(den);

disp(" "); disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n",k,b(k)); end

disp(" "); disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n",k,a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1000);

H = zeros(1,length(w));

for i = 1:length(w)

zz = exp(%i*w(i));

H(i) = horner(num,zz)/horner(den,zz);
end

HdB = 20*log10(abs(H)+1d-12);

// ---------------------------------------------------------- // GRAPH // ----------------------------------------------------------

scf(1);

plot(w,HdB);

xlabel("Digital Frequency (rad/sample)"); ylabel("Magnitude (dB)"); title("Chebyshev Type-I Digital IIR High Pass Filter");

xgrid();

xpoly([Wp Wp],[-80 10],"lines"); xpoly([Ws Ws],[-80 10],"lines");

legend(["Magnitude Response";"Wp";"Ws"]);
~~~

## PROGRAM (BPF):
~~~

clc;
clear;
clf;

// CHEBYSHEV TYPE-I DIGITAL IIR BAND PASS FILTER
// BILINEAR TRANSFORMATION

T = 1;

// MODIFIED INPUT VALUES
Ap = 1;
As = 30;

Wp1 = 0.6;
Wp2 = 1.2;

Ws1 = 0.3;
Ws2 = 1.5;

// INPUT CHECK
if Ap <= 0 then
    error("Ap must be greater than zero");
end

if As <= Ap then
    error("As must be greater than Ap");
end

if Ws1 <= 0 | Ws1 >= Wp1 then
    error("Invalid Ws1");
end

if Wp1 >= Wp2 then
    error("Invalid passband frequencies");
end

if Wp2 >= Ws2 then
    error("Invalid Ws2");
end

if Ws2 >= %pi then
    error("Ws2 must be less than pi");
end

// PREWARPING
Omega_p1 = (2/T)*tan(Wp1/2);
Omega_p2 = (2/T)*tan(Wp2/2);

Omega_s1 = (2/T)*tan(Ws1/2);
Omega_s2 = (2/T)*tan(Ws2/2);

disp("PREWARPED FREQUENCIES");
disp(Omega_p1);
disp(Omega_p2);
disp(Omega_s1);
disp(Omega_s2);

// BANDPASS PARAMETERS
B = Omega_p2 - Omega_p1;
Omega_0 = sqrt(Omega_p1*Omega_p2);

// LOW-PASS EQUIVALENT STOPBAND FREQUENCIES
Omega_LS1 = abs((Omega_s1^2-Omega_0^2)/(B*Omega_s1));
Omega_LS2 = abs((Omega_s2^2-Omega_0^2)/(B*Omega_s2));

Omega_LS = min(Omega_LS1,Omega_LS2);

// CHEBYSHEV FILTER ORDER
epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh(sqrt((10^(As/10)-1)/(10^(Ap/10)-1))) / acosh(Omega_LS);

N = ceil(N_real);

disp("FILTER PARAMETERS");
mprintf("Bandwidth B = %f\n",B);
mprintf("Center frequency = %f\n",Omega_0);
mprintf("Equivalent stopband frequency = %f\n",Omega_LS);
mprintf("Calculated order = %f\n",N_real);
mprintf("Required low-pass order = %d\n",N);
mprintf("Digital band-pass order = %d\n",2*N);
mprintf("Epsilon = %f\n",epsilon);

// NORMALIZED CHEBYSHEV POLES
mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N
    theta = %pi*(2*k-1)/(2*N);

    sigma = -sinh(mu)*sin(theta);
    omega = cosh(mu)*cos(theta);

    pk = sigma + %i*omega;
    p = [p pk];
end

// BANDPASS ANALOG POLES
p_bp = [];

for k = 1:N
    pk = p(k);

    A = 1;
    BB = -B*pk;
    C = Omega_0^2;

    root1 = (-BB + sqrt(BB^2-4*A*C))/(2*A);
    root2 = (-BB - sqrt(BB^2-4*A*C))/(2*A);

    p_bp = [p_bp root1 root2];
end

N2 = length(p_bp);

// BILINEAR TRANSFORMATION
z_poles = [];

for k = 1:N2
    zk = (1+p_bp(k)*T/2)/(1-p_bp(k)*T/2);
    z_poles = [z_poles zk];
end

// DIGITAL ZEROS
z_zeros = [];

for k = 1:N
    z_zeros = [z_zeros 1 -1];
end

// TRANSFER FUNCTION
num = poly(z_zeros,"z","roots");
den = poly(z_poles,"z","roots");

// NORMALIZE AT CENTER FREQUENCY
W0 = 2*atan(Omega_0*T/2);
zz0 = exp(%i*W0);

num_at_center = horner(num,zz0);
den_at_center = horner(den,zz0);

gain = 1/abs(num_at_center/den_at_center);

num = gain*num;

// COEFFICIENTS
b = real(coeff(num));
a = real(coeff(den));

b = b/a(1);
a = a/a(1);

// DISPLAY COEFFICIENTS
disp("DIGITAL BAND PASS FILTER");

disp("Numerator coefficients:");
disp(b);

disp("Denominator coefficients:");
disp(a);

// FREQUENCY RESPONSE
w = linspace(0,%pi,1500);
H = zeros(1,length(w));

for i = 1:length(w)
    zz = exp(%i*w(i));
    H(i) = horner(num,zz)/horner(den,zz);
end

HdB = 20*log10(abs(H)+1d-12);

// GRAPH
scf(1);
plot(w,HdB);

xlabel("Digital Frequency (rad/sample)");
ylabel("Magnitude (dB)");
title("Chebyshev Type-I Digital IIR Band Pass Filter");

xgrid();

~~~


## PROGRAM (BSF): 

~~~
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR BAND STOP FILTER // USING BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): ");

Wp1 = input("Enter lower passband frequency Wp1: "); Wp2 = input("Enter upper passband frequency Wp2: ");

Ws1 = input("Enter lower stopband frequency Ws1: "); Ws2 = input("Enter upper stopband frequency Ws2: ");

// ---------------------------------------------------------- // INPUT CHECK // ----------------------------------------------------------

if Wp1 <= 0 then error("Wp1 must be greater than zero"); end

if Wp1 >= Ws1 then error("Wp1 must be less than Ws1"); end

if Ws1 >= Ws2 then error("Ws1 must be less than Ws2"); end

if Ws2 >= Wp2 then error("Ws2 must be less than Wp2"); end

if Wp2 >= %pi then error("Wp2 must be less than pi"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p1 = (2/T).*tan(Wp1/2); Omega_p2 = (2/T).*tan(Wp2/2);

Omega_s1 = (2/T).*tan(Ws1/2); Omega_s2 = (2/T).*tan(Ws2/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p1 = %f\n",Omega_p1); mprintf("Omega_p2 = %f\n",Omega_p2); mprintf("Omega_s1 = %f\n",Omega_s1); mprintf("Omega_s2 = %f\n",Omega_s2);

// ---------------------------------------------------------- // BAND STOP PARAMETERS // ----------------------------------------------------------

B = Omega_p2-Omega_p1; Omega_0 = sqrt(Omega_p1*Omega_p2);

// Low-pass equivalent stopband frequencies Omega_LS1 = abs((BOmega_s1)/(Omega_0^2-Omega_s1^2)); Omega_LS2 = abs((BOmega_s2)/(Omega_0^2-Omega_s2^2));
Omega_LS1 = abs((B*Omega_s1)/(Omega_0^2-Omega_s1^2));
Omega_LS2 = abs((B*Omega_s2)/(Omega_0^2-Omega_s2^2));

Omega_LS = min(Omega_LS1,Omega_LS2);

// ---------------------------------------------------------- // CHEBYSHEV ORDER // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh(sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) )  / acosh(Omega_LS);

N = ceil(N_real);

disp(" "); disp("========== FILTER PARAMETERS ==========");

mprintf("Bandwidth B = %f\n",B); mprintf("Center frequency Omega_0 = %f\n",Omega_0);

mprintf("Equivalent stopband frequency = %f\n",Omega_LS);

mprintf("Calculated order = %f\n",N_real); mprintf("Required low-pass order = %d\n",N);

mprintf("Digital band-stop order = %d\n",2*N);

mprintf("Epsilon = %f\n",epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // BAND-STOP POLES // // s_lp = Bs/(s^2 + Omega_0^2) // // Equation: // ps^2 - Bs + pOmega_0^2 = 0 // ----------------------------------------------------------

p_bs = [];

for k = 1:N

pk = p(k);

A = pk;
BB = -B;
C = pk*Omega_0^2;

root1 = (-BB + sqrt(BB^2-4*A*C))/(2*A);
root2 = (-BB - sqrt(BB^2-4*A*C))/(2*A);

p_bs = [p_bs root1 root2];
end

N2 = length(p_bs);

// ---------------------------------------------------------- // BAND-STOP ANALOG ZEROS // // s = +/- j*Omega_0 // ----------------------------------------------------------

z_bs = [];

for k = 1:N

z_bs = [z_bs %i*Omega_0];
z_bs = [z_bs -%i*Omega_0];
end

// ---------------------------------------------------------- // BILINEAR TRANSFORMATION // ----------------------------------------------------------

z_poles = [];

for k = 1:N2

zk = (1+p_bs(k)*T/2)/(1-p_bs(k)*T/2);

z_poles = [z_poles zk];
end

// ---------------------------------------------------------- // DIGITAL ZEROS // ----------------------------------------------------------

z_zeros = [];

for k = 1:N

zk1 = (1+(%i*Omega_0)*T/2) / ...
      (1-(%i*Omega_0)*T/2);

zk2 = (1+(-%i*Omega_0)*T/2) / ...
      (1-(-%i*Omega_0)*T/2);

z_zeros = [z_zeros zk1 zk2];
end

// ---------------------------------------------------------- // FORM POLYNOMIALS // ----------------------------------------------------------

num = poly(z_zeros,"z","roots"); den = poly(z_poles,"z","roots");

// ---------------------------------------------------------- // NORMALIZE DC GAIN // H(0) = 1 // ----------------------------------------------------------

num_at_1 = horner(num,1); den_at_1 = horner(den,1);

gain = den_at_1/num_at_1;

num = gain*num;

// ---------------------------------------------------------- // COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

b = b/a(1); a = a/a(1);

// ---------------------------------------------------------- // DISPLAY // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL BAND STOP FILTER ==========");

disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n",k,b(k)); end

disp(" ");

disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n",k,a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1500);
~~~

## OUTPUT (LPF) : 
<img width="742" height="557" alt="image" src="https://github.com/user-attachments/assets/54e80430-099c-4101-8f5d-091f16ff4b94" />


## OUTPUT (HPF) : 
<img width="1917" height="996" alt="image" src="https://github.com/user-attachments/assets/532cd710-de50-430d-9020-9058c8cad4e4" />

## OUTPUT (BPF) : 

<img width="743" height="560" alt="image" src="https://github.com/user-attachments/assets/4c44be20-8180-42e1-90b7-ce2749a2fde8" />


## OUTPUT (BSF) : 
<img width="1912" height="1002" alt="image" src="https://github.com/user-attachments/assets/252e7bea-3c53-41db-a86c-c6d9b3e3835e" />


## RESULT: 
Thus the chebyshev filter was designed
