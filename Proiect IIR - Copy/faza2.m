%Proiect 3 IIR
%Faza 2
%Ciurez Maria Alexandra - grupa 331AC



%%a
%pastrez specificatiile de proiectare de la faza 1
load('param_proiectare_f1_a.mat','omega_p','omega_s' ,'Delta_p','Ts');

omega_p2=omega_p;
omega_s2=omega_s;
Delta_p2=Delta_p;
Delta_s2=2*Delta_p2; %dublu conform indicatiilor
Ts2=Ts;

omega_p2_n=omega_p2/pi; %frecventele normalizate
omega_s2_n=omega_s2/pi;

npct2=5000;

fprintf('specificatii faza 2 punctul a:\n');
fprintf('omega_p2 = %.4f\n', omega_p2);
fprintf('omega_s2 = %.4f\n', omega_s2);
fprintf('Delta_p2 = %4e\n', Delta_p2);
fprintf('Delta_s2 = %4e\n', Delta_s2);

%proiectez filtrul Butterworth digital cu Delta_s dublu fata de Delta_p
[B2_but, A2_but]= But_FTI(omega_p2_n,omega_s2_n, Delta_p2,Delta_s2,Ts2);
[H2_but, w2_but]=freqz(B2_but,A2_but,npct2);
H2_but_ampl=abs(H2_but);
H2_but_faza=unwrap(angle(H2_but)); %am realizat faza direct cu unwrap
M2_but=length(A2_but)-1; 

fprintf('filtrul Butterworth (Delta_s dublu) - ordin M2_but = %d\n\n', M2_but);


%verificare respectare tolerante
idx_pb2=w2_but <= omega_p2;
idx_sb2=w2_but>=omega_s2;

cond_pb2= max(abs(H2_but_ampl(idx_pb2)-1)) <=Delta_p2;
cond_sb2=max(H2_but_ampl(idx_sb2))<=Delta_s2;

fprintf('But respecta tolerantele? trecere- %d , stopare - %d\n\n', cond_pb2, cond_sb2);



%paramterii in dB pt ellip
%filtrul cauer(eliptic) 
Rp = -20 * log10(1 - Delta_p2);  %ripple banda de trecere
Rs = -20 * log10(Delta_s2);  %atenuare minima in banda de stop

%plec de la ordinul Butterworht
M_cauer=M2_but;
ok=false;

%cresc ordinul pana gasesc un filtru cauer care respecta tolerantele
while ~ok
    %proiectez filtrul eliptic de ordinul M_cauer
    [B_cauer,A_cauer]= ellip(M_cauer,Rp,Rs,omega_p2_n,'low');
    [H_cauer,w_cauer]=freqz(B_cauer,A_cauer,npct2);
    H_cauer_ampl=abs(H_cauer);


    idx_pb2=w_cauer <= omega_p2;
    idx_sb2=w_cauer>=omega_s2;

    cond_pb2= max(abs(H_cauer_ampl(idx_pb2)-1)) <=Delta_p2;
    cond_sb2=max(H_cauer_ampl(idx_sb2))<=Delta_s2;

    if cond_pb2&&cond_sb2
        ok=true; %am gasit un ordin care respecta tolerantele
    else
        M_cauer=M_cauer+1;
        if M_cauer>50
            error('Nu exista filtru Cauer fezabil pentru aceste specificatii (ordin prea mare).');
        end
    end
end

%micsorez peentru a gasi ordinul minim
while M_cauer>1
    M_test=M_cauer-1; %voi testa ordinul -1

    [B_test,A_test]= ellip(M_test,Rp,Rs,omega_p2_n,'low');
    [H_test,w_test]=freqz(B_test,A_test,npct2);
    H_test_ampl=abs(H_test);

    idx_pb2=w_test<=omega_p2;
    idx_sb2=w_test>=omega_s2;


    cond_pb2=max(abs(H_test_ampl(idx_pb2)-1)) <=Delta_p2;
    cond_sb2=max(H_test_ampl(idx_sb2)) <=Delta_s2;

    if cond_pb2&&cond_sb2
        %se poate reduce ordinul cu respectarea conditiilor si actualizez
        %filtrul
        M_cauer=M_test;
        B_cauer=B_test;
        A_cauer=A_test;
        H_cauer=H_test;
        w_cauer=w_test;
        H_cauer_ampl=H_test_ampl;
    else
        break; %nu se mai respecta conditiile deci nu se mai poate avansa
    end
end

M_cauer_min=M_cauer;
H_cauer_faza=unwrap(angle(H_cauer));

fprintf('Filtrul Cauer (eliptic) - ordin minim M_cauer_min = %d\n\n', M_cauer_min);


%erori + norme
%w but si w acuer sunt identice altfel ar trebui interpolare (dar aici sunt
%generate la fel)

eroare_ampl_2= H_cauer_ampl - H2_but_ampl; %eroarea de spectru
eroare_faza_2=H_cauer_faza - H2_but_faza;

norma_ampl_2=norm(eroare_ampl_2,2);
norma_faza_2= norm(eroare_faza_2,2);

fprintf('Normele erorii filtru Cauer vs. filtru Butterworth:\n');
fprintf('Norma erorii amplitudinilor: norma_amp_2= %.4e\n',norma_ampl_2);
fprintf('Norma erorii fazelor: norma_faza_2:%.4e\n', norma_faza_2);


%------
%reprezentari grafice
figure(9);

%filtrul butterworth stanga

subplot(3,2,1);
plot(w2_but/pi,H2_but_ampl, 'b', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('Butterworth – Modul (M = %d)', M2_but));

subplot(3,2,3);
plot(w2_but/pi, H2_but_faza, 'b', 'LineWidth', 1.3); grid on;
xlabel('\omega/\pi'); ylabel('\phi_B(\omega) [rad]');
title('Butterworth – Faza');



%filtrul cauer(eliptic) dreapta
subplot(3,2,2);
plot(w_cauer/pi, H_cauer_ampl, 'r', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('Cauer – Modul (M = %d)', M_cauer_min));

% 4. Cauer – Faza (dreapta jos)
subplot(3,2,4);
plot(w_cauer/pi, H_cauer_faza, 'r', 'LineWidth', 1.3); grid on;
xlabel('\omega/\pi'); ylabel('\phi_C(\omega) [rad]');
title('Cauer – Faza');



subplot(3,2,[5 6]);
plot(w2_but/pi, eroare_ampl_2, 'k', 'LineWidth', 1.3); grid on;
xlabel('\omega/\pi'); ylabel('Eroare amplitudine');






%%b
%pentru filtrul cauer/eliptic am realizat aceasta cerinta la punctul a,
%astfel incat aici voi realiza pentru fir1 si firls

%fir1 
M2_fir1=M2_but;
ok=false;
Mp2 =1-Delta_p2;
Omega_p2=tan(omega_p2/2);
Omega_c2=Omega_p2 / ((1 - Mp2^2)/Mp2^2)^(1/(2*M2_but));
omega_c2=2*atan(Omega_c2);
freq_c2=omega_c2/pi;

while ~ok
    h2_fir1=fir1(M2_fir1-1,freq_c2);
    [H2_fir1, w2_fir1]=freqz(h2_fir1, 1, npct2);
    H2_fir1_ampl=abs(H2_fir1);

    idx_pb2=w2_fir1<=omega_p2;
    idx_sb2=w2_fir1>=omega_s2;

    cond_pb2=max(abs(H2_fir1_ampl(idx_pb2)-1)) <=Delta_p2;
    cond_sb2=max(H2_fir1_ampl(idx_sb2))<=Delta_s2;

    if cond_pb2 && cond_sb2
        ok=true;
    else
        M2_fir1=M2_fir1+1;
    end
end

fprintf('FIR1 oridn minim M2_fir1=%d\n\n', M2_fir1);


%firls
freq_p2=omega_p2/pi;
freq_s2=omega_s2/pi;

W2=[0 freq_p2 freq_s2 1];
A2=[1 1 0 0];

M2_firls= M2_but;
ok=false;

while ~ok
    h2_firls=firls(M2_firls-1, W2,A2);
    [H2_firls, w2_firls]= freqz(h2_firls,1,npct2);
    H2_firls_ampl=abs(H2_firls);

    idx_pb2=w2_firls<=omega_p2;
    idx_sb2=w2_firls>=omega_s2;

    cond_pb2=max(abs(H2_firls_ampl(idx_pb2)-1)) <=Delta_p2;
    cond_sb2=max(H2_firls_ampl(idx_sb2))<=Delta_s2;

    if cond_pb2 && cond_sb2
       ok=true;
    else
        M2_firls= M2_firls+1;
    end
end
fprintf('FIRLS: ordin minim M2_firls = %d\n\n', M2_firls);


%erori+norme
H2_fir1_faza=unwrap(angle(H2_fir1));
H2_firls_faza=unwrap(angle(H2_firls));

eroare_amp2_fir1=H2_fir1_ampl-H2_but_ampl;
eroare_amp2_firls=H2_firls_ampl-H2_but_ampl;

norma2_ampl_fir1=norm(eroare_amp2_fir1,2);
norma2_ampl_firls=norm(eroare_amp2_firls,2);


fprintf('\nNorme ale erorilor de modul fata de Butterworth:\n');
fprintf('Cauer : %.4e (M_cauer_min=%d)\n', norma_ampl_2, M_cauer_min); 
fprintf('FIR1 : %.4e (M2_fir1=%d)\n', norma2_ampl_fir1, M2_fir1); 
fprintf('FIRLS : %.4e (M2_firls=%d)\n',norma2_ampl_firls, M2_firls);



%------------
%reprezentari grafice

figure('Name','Faza 2 – punctul b – Comparatie filtre','Position',[100 100 1200 900]); %figure(10)

% 1. Butterworth
subplot(3,2,1);
plot(w2_but/pi, H2_but_ampl, 'b', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('Butterworth – Modul (M=%d)', M2_but));
xlabel('\omega/\pi'); ylabel('|H|');

% 2. Cauer
subplot(3,2,2);
plot(w_cauer/pi, H_cauer_ampl, 'r', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('Cauer – Modul (M=%d)', M_cauer_min));
xlabel('\omega/\pi'); ylabel('|H|');

% 3. FIR1
subplot(3,2,3);
plot(w2_fir1/pi, H2_fir1_ampl, 'm', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('FIR1 – Modul (M=%d)', M2_fir1));
xlabel('\omega/\pi'); ylabel('|H|');

% 4. FIRLS
subplot(3,2,4);
plot(w2_firls/pi, H2_firls_ampl, 'g', 'LineWidth', 1.3); grid on;
xline(omega_p2/pi,'k--'); xline(omega_s2/pi,'k--');
yline(1-Delta_p2,'g--'); yline(1+Delta_p2,'g--'); yline(Delta_s2,'m--');
xlabel('\omega/\pi'); ylabel('|H(\omega)|');
title(sprintf('FIRLS – Modul (M=%d)', M2_firls));
xlabel('\omega/\pi'); ylabel('|H|');

% 5. Erori fata de Butterworth
subplot(3,2,[5 6]);
plot(w2_but/pi, eroare_amp2_fir1, 'm'); hold on;
plot(w2_but/pi, eroare_amp2_firls, 'g');

plot(w2_but/pi, eroare_amp2_fir1*0, 'k--'); % linie zero
grid on;
legend('FIR1','FIRLS');
title('Erori de modul fata de Butterworth');
xlabel('\omega/\pi'); ylabel('Eroare');




%erori fata de filtrul ideal
%am definit aici filtrul ideal
H_ideal = zeros(size(w2_but));
H_ideal(w2_but <= omega_p2) = 1;
H_ideal(w2_but >= omega_s2) = 0;  




E_but= H2_but_ampl  - H_ideal;
E_cauer= H_cauer_ampl - H_ideal;
E_fir1= H2_fir1_ampl - H_ideal;
E_firls= H2_firls_ampl - H_ideal;

n_but= norm(E_but,  2);
n_cauer= norm(E_cauer,2);
n_fir1= norm(E_fir1, 2);
n_firls= norm(E_firls,2);

fprintf('\nNorme ale erorilor de modul fata de filtrul ideal:\n');
fprintf('Butterworth : %.4e (M2_but=%d)\n', n_but, M2_but);
fprintf('Cauer : %.4e (M_cauer_min=%d)\n', n_cauer, M_cauer_min); 
fprintf('FIR1 : %.4e (M2_fir1=%d)\n', n_fir1, M2_fir1); 
fprintf('FIRLS : %.4e (M2_firls=%d)\n\n\n',n_firls, M2_firls);


%---------
%reprezentari grafice

figure('Name','Faza 2 – punctul b – Erori fata de filtrul ideal','Position',[100 100 1200 900]); %figure(11)

subplot(3,2,1);
plot(w2_but/pi, H2_but_ampl, 'b', 'LineWidth', 1.2); grid on;
title(sprintf('Butterworth – Eroare fata de ideal (M=%d)', M2_but));
xlabel('\omega/\pi'); ylabel('Eroare');

subplot(3,2,2);
plot(w_cauer/pi, H_cauer_ampl, 'r', 'LineWidth', 1.2); grid on;
title(sprintf('Cauer – Eroare fata de ideal (M=%d)', M_cauer_min));
xlabel('\omega/\pi'); ylabel('Eroare');

subplot(3,2,3);
plot(w2_fir1/pi, H2_fir1_ampl, 'm', 'LineWidth', 1.2); grid on;
title(sprintf('FIR1 – Eroare fata de ideal (M=%d)', M2_fir1));
xlabel('\omega/\pi'); ylabel('Eroare');

subplot(3,2,4);
plot(w2_firls/pi, H2_firls_ampl, 'g', 'LineWidth', 1.2); grid on;
title(sprintf('FIRLS – Eroare fata de ideal (M=%d)', M2_firls));
xlabel('\omega/\pi'); ylabel('Eroare');

subplot(3,2,[5 6]);
plot(w2_but/pi, E_but,   'b'); hold on;
plot(w2_but/pi, E_cauer, 'r');
plot(w2_but/pi, E_fir1,  'm');
plot(w2_but/pi, E_firls, 'g');
plot(w2_but/pi, 0*w2_but, 'k--'); % linie zero
grid on;
legend('Butterworth','Cauer','FIR1','FIRLS');
title('Comparatie erori fata de filtrul ideal');
xlabel('\omega/\pi'); ylabel('Eroare');






%%c
Rp2= -20*log10(1-Delta_p2); %ripple banda de trecere
Rs2= -20*log10(Delta_s2);%atenuare banda stop

%Cebisev tip 1 (cheby1) - foloseste omega_p 
M2_cheb1=M2_but; %incep cu ordinul filturlui but ca la punctele precedente
ok=false;

while ~ok
    [B2_cheb1,A2_cheb1]=cheby1(M2_cheb1,Rp2,omega_p2_n, 'low');
    [H2_cheb1,w2_cheb1]=freqz(B2_cheb1,A2_cheb1,npct2);
    H2_cheb1_ampl=abs(H2_cheb1);

    idx_pb2=w2_cheb1 <= omega_p2;
    idx_sb2=w2_cheb1 >= omega_s2;

    cond_pb2=max(abs(H2_cheb1_ampl(idx_pb2) - 1)) <= Delta_p2;
    cond_sb2=max(H2_cheb1_ampl(idx_sb2)) <= Delta_s2;

    if cond_pb2 &&cond_sb2
        ok=true;
    else
        M2_cheb1=M2_cheb1+1;
    end
end

fprintf('Cebisev I: ordin minim M2_cheb1 = %d\n', M2_cheb1);


%Cebisev tip 2(cheby2)-omega_s 
M2_cheb2=M2_but;
ok=false;

while ~ok
    [B2_cheb2,A2_cheb2]=cheby2(M2_cheb2,Rs2,omega_s2_n, 'low');
    [H2_cheb2,w2_cheb2]=freqz(B2_cheb2,A2_cheb2,npct2);
    H2_cheb2_ampl=abs(H2_cheb2);

    idx_pb2=w2_cheb2 <= omega_p2;
    idx_sb2=w2_cheb2 >= omega_s2;

    cond_pb2=max(abs(H2_cheb2_ampl(idx_pb2) - 1)) <= Delta_p2;
    cond_sb2=max(H2_cheb2_ampl(idx_sb2)) <= Delta_s2;

    if cond_pb2 &&cond_sb2
        ok=true;
    else
        M2_cheb2=M2_cheb2+1;
    end

end

fprintf('Cebisev II: ordin minim M2_cheb2 = %d\n', M2_cheb2);


%erori + norme (fata de butterworth)
H2_cheb1_faza=unwrap(angle(H2_cheb1));
H2_cheb2_faza=unwrap(angle(H2_cheb2)); %fazele filtrelor cu cheb

eroare_cheb1_ampl_b=H2_cheb1_ampl-H2_but_ampl; %eroarea de spectru fata de butterworth
eroare_cheb2_ampl_b=H2_cheb2_ampl-H2_but_ampl;


norma_cheb1=norm(eroare_cheb1_ampl_b, 2); 
norma_cheb2=norm(eroare_cheb2_ampl_b, 2);
fprintf('\nNorme ale erorilor fata de Butterworth:\n'); 
fprintf('Cebisev I : %.4e (M=%d)\n', norma_cheb1, M2_cheb1); 
fprintf('Cebisev II : %.4e (M=%d)\n', norma_cheb2, M2_cheb2);



%------------
%reprezentari grafice (trebuie sa fie ca la punctul e faza 1 dar inca nu
%sunt momentan)
figure('Name','Faza 2 – punctul c – Cebisev I & II','Position',[100 100 1200 900]); %figure(12)

subplot(3,2,1);
plot(w2_cheb1/pi, H2_cheb1_ampl, 'b', 'LineWidth', 1.3); grid on;
title(sprintf('Cebisev I – Modul (M=%d)', M2_cheb1));

subplot(3,2,2);
plot(w2_cheb2/pi, H2_cheb2_ampl, 'r', 'LineWidth', 1.3); grid on;
title(sprintf('Cebisev II – Modul (M=%d)', M2_cheb2));

subplot(3,2,[3 4]);
plot(w2_but/pi, eroare_cheb1_ampl_b, 'b'); hold on;
plot(w2_but/pi, eroare_cheb2_ampl_b, 'r');
grid on;
legend('Cheb I','Cheb II');
title('Erori fata de Butterworth');
xlabel('\omega/\pi'); ylabel('Eroare');






%erori + norme (fata de filtrul ideal)
eroare_cheb1_ampl=H2_cheb1_ampl-H_ideal; %eroarea de spectru fata de ideal
eroare_cheb2_ampl=H2_cheb2_ampl-H_ideal;



%------------
%reprezentari grafice


figure('Name','Faza 2 – punctul c – Cebisev I & II (ideal)','Position',[100 100 1200 900]);%figure(13)

%spectru cheb1
subplot(3,2,1);
plot(w2_cheb1/pi, H2_cheb1_ampl, 'b', 'LineWidth', 1.3); grid on;
title(sprintf('Cebisev I – Modul (M=%d)', M2_cheb1));
xlabel('\omega/\pi'); ylabel('|H|');

%spectru cheb2
subplot(3,2,2);
plot(w2_cheb2/pi, H2_cheb2_ampl, 'r', 'LineWidth', 1.3); grid on;
title(sprintf('Cebisev II – Modul (M=%d)', M2_cheb2));
xlabel('\omega/\pi'); ylabel('|H|');

%spectru db cheb1
subplot(3,2,3);
plot(w2_cheb1/pi, db(H2_cheb1_ampl), 'b', 'LineWidth', 1.3); grid on;
title('Cebisev I – Modul (dB)');
xlabel('\omega/\pi'); ylabel('Magnitude (dB)');

%spectru db cheb2
subplot(3,2,4);
plot(w2_cheb2/pi, db(H2_cheb2_ampl), 'r', 'LineWidth', 1.3); grid on;
title('Cebisev II – Modul (dB)');
xlabel('\omega/\pi'); ylabel('Magnitude (dB)');

%5-6 erori fata de ideal
subplot(3,2,[5 6]);
plot(w2_but/pi, eroare_cheb1_ampl, 'b', 'LineWidth', 1.2); hold on;
plot(w2_but/pi, eroare_cheb2_ampl, 'r', 'LineWidth', 1.2);
plot(w2_but/pi, 0*w2_but, 'k--'); % linie zero
grid on;
legend('Cebisev I','Cebisev II');
title('Erori fata de filtrul ideal');
xlabel('\omega/\pi'); ylabel('Eroare');


norm_eroare_cheb1_ampl=norm(eroare_cheb1_ampl,2);
norm_eroare_cheb2_ampl=norm(eroare_cheb2_ampl,2);

fprintf('\nNorme ale erorilor fata de ideal:\n'); 
fprintf('Cebisev I : %.4e (M=%d)\n', norm_eroare_cheb1_ampl, M2_cheb1); 
fprintf('Cebisev II : %.4e (M=%d)\n', norm_eroare_cheb2_ampl, M2_cheb2);
