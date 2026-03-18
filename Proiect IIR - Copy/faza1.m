%Proiect 3 IIR
%Faza 1
%Ciurez Maria Alexandra - grupa 331AC

%%a
ng=3;
ns=11;

[omega_p,omega_s,Delta_p,Ts] = PS_PRJ_3_Faza_1a(ng,ns); %initiez apelul conform indiatiilor

Delta_s=Delta_p; %toleranta din banda de stop este egala cu Delta_p
disp([omega_p, omega_s, Delta_p, Delta_s, Ts]);
save('param_proiectare_f1_a.mat', 'omega_p', 'omega_s', 'Delta_p', 'Ts'); %salvez parametrii de proiectare 




%normalizez omegaurile
omega_p_n= omega_p/pi;
omega_s_n=omega_s/pi;

npct=5000; %nr de puncte al rezolutiei de reprezentare conform indicatiilor pt studenti


[B,A]=But_FTI(omega_p_n, omega_s_n, Delta_p, Delta_s, Ts);
[H,w]=freqz(B,A,npct);%am fol functia freqz cu argumente de iesire 
H_ampl=abs(H); %fol functia abs pentru ammplitudine
H_ampl_db=db(H_ampl); %functia db pentru amplitudine in decibeli conform indicatiilor pt studenti
faza=angle(H); %faza bruta cu rupturi
faza_unwrap=unwrap(faza); %faza fara rupturi (continua)




%calculul pulsatiei de taiere cu formulele 6.19 si 6.27
M = length(A)-1;
Omega_p= 2/Ts * tan(omega_p/2);
Mp=1-Delta_p; %am calculat si toleranta Mp
Omega_c=Omega_p/(((1-Mp*Mp)/(Mp*Mp))^(1/(2*M)));
omega_c=2*atan((Omega_c*Ts)/2);
disp(omega_c);


%convertirea tolerantelor in db 
Mp_db=db(Mp);
Ms=Delta_s;
Ms_db=db(Ms);


%reprezentari grafice


figure(1);

subplot(3,1,1);
grid on;
plot(w,H_ampl, 'b', 'LineWidth', 1.3); %caracteristica liniara, ampliudine 
xlabel('\omega [rad/sample]'); ylabel('|H(\omega)|'); title('Caracteristica in frecventa – Modul (liniar)');
hold on;
plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_c omega_c], ylim, 'b-', 'LineWidth', 1);

plot([0 pi], [1+Delta_p 1+Delta_p], 'g--', 'LineWidth', 1.2);
plot([0 pi], [1-Delta_p 1-Delta_p], 'g--', 'LineWidth', 1.2);
plot([0 pi], [Ms Ms], 'r--', 'LineWidth', 1.2);

hold off;
grid on;

info_str = sprintf('T_s = %.4f s   |   M = %d', Ts, M);


x_pos = 0.75 * pi;                % spre dreapta
y_pos = max(H_ampl) * 0.85;       % sub maxim

text(x_pos, y_pos, info_str, ...
     'FontSize', 11, 'Color', 'k', 'FontWeight', 'bold');










subplot(3,1,2);
plot(w,H_ampl_db, 'r', 'LineWidth', 1.3); %afisez amplitudinea in decibeli
xlabel('\omega [rad/sample]');
ylabel('Modulul [db]');
title('Graficul modulului in db');
hold on;
plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_c omega_c], ylim, 'b-', 'LineWidth', 1);

plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1.2);
plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1.2);
plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1.2);
hold off;
grid on;

info_str = sprintf('T_s = %.4f s   |   M = %d', Ts, M);

x_pos = 0.75 * pi;                % spre dreapta
y_pos = max(H_ampl) * 0.85;       % sub maxim

text(x_pos, y_pos, info_str, ...
     'FontSize', 11, 'Color', 'k', 'FontWeight', 'bold');








subplot(3,1,3);
plot(w,faza_unwrap, 'r', 'LineWidth', 1.3);
xlabel('\omega [rad/sample]'); 
ylabel('Faza [rad]'); 
title('Caracteristica in frecventa – Faza (unwrap)');
hold off;
grid on;







%%b
%am realizat functia But_FTI_b intr-un fisier separat unde este explicata
%aici o voi folosi doar pentru a realiza graficele ca la puncutl a si
%pentru a realiza graficele de eroare si diferentele intre cele 2 filtre

[B_b, A_b]= But_FTI_b(omega_p_n, omega_s_n, Delta_p, Delta_s, Ts);
[H_b,w_b]=freqz(B_b,A_b,npct);
H_ampl_b=abs(H_b);
H_ampl_db_b=db(H_ampl_b);
faza_b=angle(H_b); %faza bruta cu rupturi
faza_unwrap_b=unwrap(faza_b); %faza fara rupturi (continua)




%transformarea pseudo-Tustin nu mai pastreaza aceeasi relatie intre ordinul
%analogic si cel digiat motiv pt care voi recalcula M ca in functia
%But_FTI_b (nu vreau sa modific sa mi-l returneze ca parametru pe langa B
%si A


FN_b=(1-Mp^2)/(Mp^2);

Omega_p_b= (1/Ts) * tan(omega_p/2);
Omega_s_b = (1/Ts) * tan(omega_s/2);

M_b= ceil( log((1-Delta_s)/Delta_s/FN_b) / (2*log(Omega_s_b/Omega_p_b)) ); % egal cu ordinul filtrului analogic

Omega_c_b = Omega_p_b / (FN_b^(1/(2*M_b)));

omega_c_b=2*atan(Omega_c_b*Ts);
disp(omega_c_b);


%reprezentari grafice pentru punctul b
figure(2);

subplot(3,1,1);
grid on;
plot(w_b,H_ampl_b, 'b', 'LineWidth', 1.3); %caracteristica liniara, ampliudine 
xlabel('\omega [rad/sample]'); ylabel('|H(\omega)|'); title('Caracteristica in frecventa – Modul (liniar)');
hold on;
plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_c_b omega_c_b], ylim, 'b-', 'LineWidth', 1);

plot([0 pi], [1+Delta_p 1+Delta_p], 'g--', 'LineWidth', 1.2);
plot([0 pi], [1-Delta_p 1-Delta_p], 'g--', 'LineWidth', 1.2);
plot([0 pi], [Ms Ms], 'r--', 'LineWidth', 1.2);

hold off;
grid on;

info_str = sprintf('T_s = %.4f s   |   M_b = %d', Ts, M_b);


x_pos = 0.75 * pi;                % spre dreapta
y_pos = max(H_ampl_b) * 0.85;       % sub maxim

text(x_pos, y_pos, info_str, ...
     'FontSize', 11, 'Color', 'k', 'FontWeight', 'bold');










subplot(3,1,2);
plot(w_b,H_ampl_db_b, 'r', 'LineWidth', 1.3); %afisez amplitudinea in decibeli
xlabel('\omega [rad/sample]');
ylabel('Modulul [db]');
title('Graficul modulului in db');
hold on;
plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1.2);
plot([omega_c_b omega_c_b], ylim, 'b-', 'LineWidth', 1);

plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1.2);
plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1.2);
plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1.2);
hold off;
grid on;

info_str = sprintf('T_s = %.4f s   |   M_b = %d', Ts, M_b);

x_pos = 0.75 * pi;                % spre dreapta
y_pos = max(H_ampl_b) * 0.85;       % sub maxim

text(x_pos, y_pos, info_str, ...
     'FontSize', 11, 'Color', 'k', 'FontWeight', 'bold');








subplot(3,1,3);
plot(w_b,faza_unwrap_b, 'r', 'LineWidth', 1.3);
xlabel('\omega [rad/sample]'); 
ylabel('Faza [rad]'); 
title('Caracteristica in frecventa – Faza (unwrap)');
hold off;
grid on;

%calculul erorilor
eroare_frecv= abs(H_ampl_b - H_ampl);
eroare_faza= abs(faza_unwrap_b- faza_unwrap);

%normele erorilor
norma_eroare_frecv= norm(eroare_frecv,2);
norma_eroare_faza= norm(eroare_faza,2);

%reprezentari grafice pentru erori si norme conform indicatiilor
figure(3);
subplot(2,1,1); plot(w_b, eroare_frecv, 'b', 'LineWidth', 1.3); grid on;
text(0.05*pi, max(eroare_frecv)+0.05, ...
    sprintf('Norma erorii (modul) = %.4e', norma_eroare_frecv), ...
    'FontSize', 11, 'FontWeight', 'bold', 'Color', 'k');
title('Graficul erorii pentru caracteristica in frecventa');


subplot(2,1,2);
plot(w_b,eroare_faza,'b', 'LineWidth', 1.3);grid on;
text(0.05*pi, max(eroare_faza)+0.05, ...
    sprintf('Norma erorii (modul) = %.4e', norma_eroare_faza), ...
    'FontSize', 11, 'FontWeight', 'bold', 'Color', 'k');
title('Graficul erorii pentru faza');















%%c
%Ts-uri inferioare
Ts_inf= [0.1*Ts, Ts/4, Ts/2, 3*Ts/4];


%Ts-uri superioare
Ts_sup= [ 5*Ts/4, 7*Ts/4, 9*Ts/4, 3*Ts];








%pentru But_FTI
%subploturi pentru Ts -urile inferiare, am folosit functia de la punctul a

figure(4);
sgtitle('Ts-urile inferioare But_FTI - Ts_inf= [0.1*Ts, Ts/4, Ts/2, 3*Ts/4]');
for k=1:4
    Ts_k=Ts_inf(k);
    [Bk,Ak]= But_FTI(omega_p_n, omega_s_n, Delta_p, Delta_s, Ts_k);
    [Hk, wk]= freqz(Bk,Ak,npct);


    Hk_db=db(abs(Hk)); %am calculat doar spectrul filtrului in decibeli
    fazak = unwrap(angle(Hk)); %faza cu unwrap
    
    eroare_frecv_db_k = abs(Hk)- H_ampl ; %calculul erorilor, scad din valorile curente valorile obtinute la pct a
    eroare_faza_k=fazak - faza_unwrap;

    norma_frecv_k= norm(eroare_frecv_db_k,2);
    norma_faza_k= norm(eroare_faza_k,2);



    %------------------
    %reprezentari grafice
    %spectrul in db
    subplot(4,4,k);
    plot(wk, Hk_db, 'b', 'LineWidth', 1); grid on;
    title(sprintf('Spectrul in db Ts = %.4f', Ts_k));
    hold on;
    plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);


plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1);
plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1);
plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1);


    %eroarea spectrala + norma erorii (pe grafic)
    subplot(4,4,4+k);
    plot(wk,eroare_frecv_db_k,'LineWidth', 1);grid on;
    title(sprintf('Eroarea spectrala'));
    text(0.1*pi, max(eroare_frecv_db_k)*0.8, ...
    sprintf('Norma = %.3e', norma_frecv_k), ... 
        'FontSize', 10, 'FontWeight', 'bold');


    %faza
    subplot(4,4,8+k);
    plot(wk, fazak, 'm', 'LineWidth', 1); grid on;
    title(sprintf('Faza'))

    %eroarea fazei fata de filtrul de la punctul a + norma erorii (pe
    %grafic
    subplot(4,4,12+k);
    plot(wk, eroare_faza_k, 'k', 'LineWidth', 1.2); grid on;
   text(0.1*pi, max(eroare_faza_k)*0.8, ... 
       sprintf('Norma = %.3e', norma_faza_k), ...
       'FontSize', 10, 'FontWeight', 'bold');
   title('Eroarea de faza');

end





%subploturi pentru Ts-urile superioare
figure(5);
sgtitle('Ts-urile superioare But_FTI- Ts_sup= [ 5*Ts/4, 7*Ts/4, 9*Ts/4, 3*Ts];');
for k=1:4
    Ts_k=Ts_sup(k);
    [Bk,Ak]= But_FTI(omega_p_n, omega_s_n, Delta_p, Delta_s, Ts_k);
    [Hk, wk]= freqz(Bk,Ak,npct);


    Hk_db=db(abs(Hk)); %am calculat doar spectrul filtrului in decibeli
    fazak = unwrap(angle(Hk)); %faza cu unwrap
    
    eroare_frecv_db_k = abs(Hk)- H_ampl ; %calculul erorilor, scad din valorile curente valorile obtinute la pct a
    eroare_faza_k=fazak - faza_unwrap;

    norma_frecv_k= norm(eroare_frecv_db_k,2);
    norma_faza_k= norm(eroare_faza_k,2);



    %------------------
    %reprezentari grafice
    %spectrul in db
    subplot(4,4,k);
    plot(wk, Hk_db, 'b', 'LineWidth', 1); grid on;
    title(sprintf('Spectrul in db Ts = %.4f', Ts_k));
    hold on;
    plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);


plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1);
plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1);
plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1);


    %eroarea spectrala + norma erorii (pe grafic)
    subplot(4,4,4+k);
    plot(wk,eroare_frecv_db_k,'LineWidth', 1);grid on;
    title(sprintf('Eroarea spectrala'));
    text(0.1*pi, max(eroare_frecv_db_k)*0.8, ...
    sprintf('Norma = %.3e', norma_frecv_k), ... 
        'FontSize', 10, 'FontWeight', 'bold');


    %faza
    subplot(4,4,8+k);
    plot(wk, fazak, 'm', 'LineWidth', 1); grid on;
    title(sprintf('Faza'))

    %eroarea fazei fata de filtrul de la punctul a + norma erorii (pe
    %grafic
    subplot(4,4,12+k);
    plot(wk, eroare_faza_k, 'k', 'LineWidth', 1.2); grid on;
   text(0.1*pi, max(eroare_faza_k)*0.8, ... 
       sprintf('Norma = %.3e', norma_faza_k), ...
       'FontSize', 10, 'FontWeight', 'bold');
   title('Eroarea de faza');

end



%pentru But_FTI_b


%subploturi pentru Ts -urile inferiare, am folosit functia de la punctul b









%%d




%specificatii fixe
omega_p_d = omega_p_n; 
omega_s_d = omega_s_n;
Ts_d      =Ts;        


Delta_base=Delta_p;  
Delta_coeficienti=[1/2, 1, 3/2, 2]; 
[Dp_c, Ds_c] =meshgrid(Delta_coeficienti,Delta_coeficienti);
perechi_delta_coeficienti= [Dp_c(:), Ds_c(:)];


Delta_valori= Delta_base*Delta_coeficienti; 
[Dp_v, Ds_v] = meshgrid(Delta_valori, Delta_valori);
Delta_comb=[Dp_v(:), Ds_v(:)]; %combinatiile 



% 
figure(6); 
sgtitle('primele 8 combinatii {Δp, Δs}');




for k = 1:8
    coef_p = perechi_delta_coeficienti(k,1);
    coef_s = perechi_delta_coeficienti(k,2);
    Delta_p_k = Delta_comb(k,1);
    Delta_s_k = Delta_comb(k,2);

    [Bd, Ad] = But_FTI(omega_p_n, omega_s_n, Delta_p_k, Delta_s_k, Ts);
    [Hd, wd] = freqz(Bd, Ad, npct);
    H_ampl_d = abs(Hd);
    fazad = unwrap(angle(Hd));
    Md = length(Ad) - 1;

    col=mod(k-1, 4) +1;
    lin=floor((k-1)/4);

    subplot(4,4,lin*8+col);
    plot(wd, H_ampl_d, 'b', 'LineWidth', 1.2); grid on;
    title(sprintf('Δp = %.1fΔ, Δs = %.1fΔ', coef_p, coef_s));
    xlabel('\omega [rad/sample]'); ylabel('|H(\omega)|');

    hold on;
    plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
    plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);
    plot([omega_c omega_c], ylim, 'b-', 'LineWidth', 1);

    plot([0 pi], [1+Delta_p_k 1+Delta_p_k], 'g--', 'LineWidth', 1);
    plot([0 pi], [1-Delta_p_k 1-Delta_p_k], 'g--', 'LineWidth', 1);
    plot([0 pi], [Delta_s_k Delta_s_k], 'r--', 'LineWidth', 1);

    text(0.75*pi, max(H_ampl_d)*0.85, ...
         sprintf('M = %d', Md), ...
         'FontSize', 9, 'FontWeight', 'bold');
    hold off;



    % faza
    subplot(4,4,lin*8+col+4);
    plot(wd, fazad, 'm', 'LineWidth', 1); grid on;
    title(sprintf('Ordinul M = %d', Md));
    ylabel('Faza [rad]');
end






%-----varianta cu pectrul in decibeli (ctrl+r comenteaza tot)
% (ctrl+t decomenteaza tot)
% for k = 1:8
%     coef_p=perechi_delta_coeficienti(k,1);
%     coef_s=perechi_delta_coeficienti(k,2);
%     Delta_p_k =Delta_comb(k,1);
%     Delta_s_k =Delta_comb(k,2);
% 
%     [Bd, Ad] =But_FTI(omega_p_d, omega_s_d, Delta_p_k, Delta_s_k, Ts_d);
%     [Hd, wd] =freqz(Bd, Ad, npct);
% 
%     Hd_db = db(abs(Hd));
%     fazad = unwrap(angle(Hd));
%     Md = length(Ad)-1;
% 
%     % spectrul in db 
%     subplot(4,4,k);
%     plot(wd, Hd_db, 'b', 'LineWidth', 1); grid on;
%     %title(sprintf('Δp=%.3e, Δs=%.3e', Delta_p_k, Delta_s_k));%pentru a
%     %afisa valoarea efectiva , nu coeficient *baza
%     title(sprintf('Δp = %.1fΔ, Δs = %.1fΔ', coef_p, coef_s));
%     ylabel('|H| [dB]');
%     hold on;
% plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
% plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);
% 
% 
% plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1);
% plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1);
% plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1);
% 
% 
% 
%     % faza
%     subplot(4,4,8+k);
%     plot(wd, fazad, 'm', 'LineWidth', 1); grid on;
%     title(sprintf('Ordinul M = %d', Md));
%     ylabel('Faza [rad]');
% end


figure(7); clf;
sgtitle('ultimele 8 combinații {Δp, Δs}');

for k = 9:16
     coef_p = perechi_delta_coeficienti(k,1);
    coef_s = perechi_delta_coeficienti(k,2);
    Delta_p_k = Delta_comb(k,1);
    Delta_s_k = Delta_comb(k,2);

    [Bd, Ad] = But_FTI(omega_p_n, omega_s_n, Delta_p_k, Delta_s_k, Ts);
    [Hd, wd] = freqz(Bd, Ad, npct);
    H_ampl_d = abs(Hd);
    fazad = unwrap(angle(Hd));
    Md = length(Ad) - 1;

    col=mod(k-9, 4)+1;
    lin=floor((k-9)/4);


    subplot(4,4,lin*8+col);
    plot(wd, H_ampl_d, 'b', 'LineWidth', 1.2); grid on;
    title(sprintf('Δp = %.1fΔ, Δs = %.1fΔ', coef_p, coef_s));
    xlabel('\omega [rad/sample]'); ylabel('|H(\omega)|');

    hold on;
    plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
    plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);
    plot([omega_c omega_c], ylim, 'b-', 'LineWidth', 1);

    plot([0 pi], [1+Delta_p_k 1+Delta_p_k], 'g--', 'LineWidth', 1);
    plot([0 pi], [1-Delta_p_k 1-Delta_p_k], 'g--', 'LineWidth', 1);
    plot([0 pi], [Delta_s_k Delta_s_k], 'r--', 'LineWidth', 1);

    text(0.75*pi, max(H_ampl_d)*0.85, ...
         sprintf('M = %d', Md), ...
         'FontSize', 9, 'FontWeight', 'bold');
    hold off;

    subplot(4,4,lin*8+col+4);
    plot(wd, fazad, 'm', 'LineWidth', 1.2); grid on;
    title(sprintf('Ordinul M = %d', Md));
    ylabel('Faza [rad]');
end







% figure(7); clf;
% sgtitle('ultimele ltimele 8 combinații {Δp, Δs}');
% 
% for k = 9:16
%     coef_p=perechi_delta_coeficienti(k,1);
%     coef_s=perechi_delta_coeficienti(k,2);
%     Delta_p_k =Delta_comb(k,1);
%     Delta_s_k =Delta_comb(k,2);
% 
% 
%     [Bd, Ad] =But_FTI(omega_p_d, omega_s_d, Delta_p_k, Delta_s_k, Ts_d);
%     [Hd, wd] =freqz(Bd, Ad, npct);
% 
%     Hd_db = db(abs(Hd));
%     fazad = unwrap(angle(Hd));
%     Md = length(Ad)-1;
% 
% 
%     subplot(4,4,k-8);
%     plot(wd, Hd_db, 'b', 'LineWidth', 1); grid on;
%     %title(sprintf('Δp=%.3e, Δs=%.3e', Delta_p_k, Delta_s_k));%pentru a
%     %afisa valoarea efectiva , nu coeficient *baza
%     title(sprintf('Δp = %.1fΔ, Δs = %.1fΔ', coef_p, coef_s));
%     ylabel('|H| [dB]');
%     hold on;
% plot([omega_p omega_p], ylim, 'k--', 'LineWidth', 1);
% plot([omega_s omega_s], ylim, 'k--', 'LineWidth', 1);
% 
% 
% plot([0 pi], [Mp_db Mp_db], 'g--', 'LineWidth', 1);
% plot([0 pi], [-Mp_db -Mp_db], 'g--', 'LineWidth', 1);
% plot([0 pi], [Ms_db Ms_db], 'r--', 'LineWidth', 1);
% 
%     subplot(4,4,8+(k-8));
%     plot(wd, fazad, 'm', 'LineWidth', 1.2); grid on;
%     title(sprintf('Ordinul M = %d', Md));
%     ylabel('Faza [rad]');
% end










%%e


%proiectarea filtrelor FIR folosind FIR1 si FIRLS
%comparatie cu filtrul IIR Butterworth de la pct a


% date fixate de la punctul a

omega_p_e=omega_p;      
omega_s_e=omega_s;      
Delta_p_e=Delta_p;
Delta_s_e= Delta_s;
M_e      =M;           


%parametru comun
npct_e=5000;


% FIR1 – metoda ferestrei


% calcul omega_c conform rel. (6.6) si (6.27)
Mp_e = 1-Delta_p_e;
Omega_p_e =tan(omega_p_e/2);
Omega_c_e= Omega_p_e / ((1-Mp_e^2)/Mp_e^2)^(1/(2*M_e));
omega_c_e = 2*atan(Omega_c_e);

freq_c_e= omega_c_e/pi;

M_fir1 = M_e;
ok = false; %parametru boolean pentru a verifica conditii

while ~ok
    h_fir1=fir1(M_fir1-1, freq_c_e);     % FIR1 cere ordinul M-1
    [He, we] = freqz(h_fir1,1,npct_e);
    He_ampl= abs(He);

    idx_p=we<=omega_p_e;
    idx_s=we>=omega_s_e;

    cond_p= max(abs(He_ampl(idx_p)-1)) <= Delta_p_e;
    cond_s =max(He_ampl(idx_s)) <= Delta_s_e;

    if cond_p && cond_s
        ok=true;
    else
        M_fir1=M_fir1+1;
    end
end

fprintf('FIR1: ordin minim M = %d\n', M_fir1);


% FIRLS-metoda least squares

freq_p = omega_p_e/pi;
freq_s = omega_s_e/pi;

W_e=[0 freq_p freq_s 1];
A_e=[1 1 0 0];

M_firls=M_e;
ok=false;

while ~ok
    h_firls = firls(M_firls-1, W_e, A_e);
    [He1, we1] = freqz(h_firls,1,npct_e);
    He1_ampl = abs(He1);

    idx_p=we1<=omega_p_e;
    idx_s=we1>=omega_s_e;

    cond_p = max(abs(He1_ampl(idx_p)-1))<=Delta_p_e;
    cond_s = max(He1_ampl(idx_s))<=Delta_s_e;

    if cond_p && cond_s
        ok = true;
    else
        M_firls = M_firls + 1;
    end
end

fprintf('FIRLS:ordin minim M = %d\n', M_firls);



%comparatie matemaica cu filtrul de la punctul a (calculez erori, norme
%pentru a le pune pe grafic)

% Se presupune ca H_a este deja calculat la punctul a
eroare_amp_fir1 =abs(He) - abs(H);
eroare_faza_fir1=unwrap(angle(He)) - unwrap(angle(H));

eroare_amp_firls =abs(He1) - abs(H);
eroare_faza_firls=unwrap(angle(He1)) - unwrap(angle(H));

norma_amp_fir1  =norm(eroare_amp_fir1,2);
norma_faza_fir1 =norm(eroare_faza_fir1,2);

norma_amp_firls  =norm(eroare_amp_firls,2);
norma_faza_firls =norm(eroare_faza_firls,2);

fprintf('\nNorme erori fata de Butterworth:\n');
fprintf('FIR1:||e_amp||= %.3e ,||e_faza|| = %.3e\n', ...
        norma_amp_fir1, norma_faza_fir1);
fprintf('FIRLS:||e_amp||= %.3e ,||e_faza|| = %.3e\n', ...
        norma_amp_firls, norma_faza_firls);










% %fir1
% 
% figure('Name','FIR1');
% subplot(2,2,1)
% plot(we,db(abs(He)),'LineWidth',1.2); grid on;
% xline(omega_p,'k--'); xline(omega_s,'k--');
% yline(db(1-Delta_p_e),'g--'); yline(db(1+Delta_p_e),'g--');
% yline(db(Delta_s_e),'r--');
% xlabel('\omega [rad/sample]');
% ylabel('|H| [dB]');
% title(sprintf('FIR1 – (M = %d)',M_fir1));
% 
% subplot(2,2,2)
% plot(we,unwrap(angle(He)),'LineWidth',1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Faza [rad]');
% title('FIR1–Faza');
% 
% 
% 
% subplot(2,2,3);
% plot(we, eroare_amp_fir1, 'LineWidth', 1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Eroare amplitudine');
% title('Eroare spectru–FIR1 vs Butterworth');
% 
% subplot(2,2,4);
% plot(we, eroare_faza_fir1, 'LineWidth', 1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Eroare faza [rad]');
% title('Eroare faza–FIR1 vs Butterworth');
% 
% 
% 
% 
% 
% % firls
% 
% figure('Name','FIRLS');
% subplot(2,2,1)
% plot(we1,db(abs(He1)),'LineWidth',1.2); grid on;
% xline(omega_p_e,'k--'); xline(omega_s_e,'k--');
% yline(db(1-Delta_p_e),'g--'); yline(db(1+Delta_p_e),'g--');
% yline(db(Delta_s_e),'r--');
% xlabel('\omega [rad/sample]');
% ylabel('|H| [dB]');
% title(sprintf('FIRLS–(M = %d)',M_firls));
% 
% subplot(2,2,2)
% plot(we1,unwrap(angle(He1)),'LineWidth',1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Faza [rad]');
% title('FIRLS–Faza');
% 
% 
% 
% subplot(2,2,3);
% plot(we1, eroare_amp_firls, 'LineWidth', 1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Eroare amplitudine');
% title('Eroare spectru–FIRLS vs Butterworth');
% 
% subplot(2,2,4);
% plot(we1, eroare_faza_firls, 'LineWidth', 1.2); grid on;
% xlabel('\omega [rad/sample]');
% ylabel('Eroare faza [rad]');
% title('Eroare faza–FIRLS vs Butterworth');
% 



figure(8);

% FIR1 – stânga
subplot(3,2,1);
plot(we, abs(He), 'b', 'LineWidth', 1.3); grid on;
xline(omega_p,'k--'); xline(omega_s,'k--');
yline(1+Delta_p,'g--'); yline(1-Delta_p,'g--'); yline(Delta_s,'r--');
xlabel('\omega [rad/sample]'); ylabel('|H|');
title(sprintf('FIR1 – Modul (M = %d)', M_fir1));

subplot(3,2,3);
plot(we, db(abs(He)), 'b', 'LineWidth', 1.3); grid on;
xline(omega_p,'k--'); xline(omega_s,'k--');
yline(db(1+Delta_p),'g--'); yline(db(1-Delta_p),'g--'); yline(db(Delta_s),'r--');
xlabel('\omega [rad/sample]'); ylabel('|H| [dB]');
title('FIR1 – Modul în decibeli');

subplot(3,2,5);
plot(we, eroare_amp_fir1, 'k', 'LineWidth', 1.3); grid on;
xlabel('\omega [rad/sample]'); ylabel('Eroare amplitudine');
title(sprintf('Eroare–FIR1 vs Butterworth(norm= %.2f)', norma_amp_fir1));

% FIRLS – dreapta
subplot(3,2,2);
plot(we1, abs(He1), 'r', 'LineWidth', 1.3); grid on;
xline(omega_p,'k--'); xline(omega_s,'k--');
yline(1+Delta_p,'g--'); yline(1-Delta_p,'g--'); yline(Delta_s,'r--');
xlabel('\omega [rad/sample]'); ylabel('|H|');
title(sprintf('FIRLS – Modul (M = %d)', M_firls));

subplot(3,2,4);
plot(we1, db(abs(He1)), 'r', 'LineWidth', 1.3); grid on;
xline(omega_p,'k--'); xline(omega_s,'k--');
yline(db(1+Delta_p),'g--'); yline(db(1-Delta_p),'g--'); yline(db(Delta_s),'r--');
xlabel('\omega [rad/sample]'); ylabel('|H| [dB]');
title('FIRLS–Modul în decibeli');

subplot(3,2,6);
plot(we1, eroare_amp_firls, 'm', 'LineWidth', 1.3); grid on;
xlabel('\omega [rad/sample]'); ylabel('Eroare amplitudine');
title(sprintf('Eroare–FIRLS vs Butterworth(norm= %.2f)', norma_amp_firls));
