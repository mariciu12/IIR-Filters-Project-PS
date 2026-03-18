%Proiect 3 IIR
%Faza 3
%Ciurez Maria Alexandra - grupa 331AC

%specificatii  (conform indicatiilor)
Delta_p3=0.05; %delta_p 5%
at3=30; %atenuare de 30db in banda de stopare

load('param_proiectare_f1_a.mat','omega_p','omega_s' ,'Delta_p','Ts'); %iau paramterii salvati de la faza 1
Ts3=Ts; %obtinut din faz1

ng=3;
ns=11;
omega_p3 = PS_PRJ_3_Faza_3(ng,ns) ;
omega_s3 = omega_p3 + pi/33;

omega_p3_n=omega_p3/pi;
omega_s3_n=omega_s3/pi;

npct3=5000;

Delta_s3=10^(-at3/20);


%proiectarea filtrelor standard iir


%Butterworth
Rp3_db=-20*log10(1-Delta_p3); %ripple in db

[M3_but,omega_c3_but]=buttord(omega_p3_n,omega_s3_n, Rp3_db,at3);
[B3_but, A3_but]= butter(M3_but,omega_c3_but,'low');

[H3_but, w3_but]=freqz(B3_but, A3_but,npct3);
H3_but_ampl=abs(H3_but);


%Cauer(eliptic)
[M3_cauer, omega_c3_cauer]=ellipord(omega_p3_n,omega_s3_n,Rp3_db,at3);
[B3_cauer,A3_cauer]= ellip(M3_cauer,Rp3_db,at3,omega_c3_cauer,'low');

[H3_cauer, ~] = freqz(B3_cauer, A3_cauer,npct3);
H3_cauer_ampl=abs(H3_cauer);


%Cebisev 1 (cheby1)
[M3_cheb1,omega_c3_cheb1]=cheb1ord(omega_p3_n,omega_s3_n,Rp3_db,at3);
[B3_cheb1, A3_cheb1]=cheby1(M3_cheb1, Rp3_db,omega_c3_cheb1,'low' );

[H3_cheb1,~]=freqz(B3_cheb1, A3_cheb1,npct3);
H3_cheb1_ampl=abs(H3_cheb1);


%Cebisev 2 (cheby2)
[M3_cheb2,omega_c3_cheb2]=cheb2ord(omega_p3_n,omega_s3_n,Rp3_db,at3);
[B3_cheb2, A3_cheb2]=cheby2(M3_cheb2, at3,omega_c3_cheb2,'low' );

[H3_cheb2,~]=freqz(B3_cheb2, A3_cheb2,npct3);
H3_cheb2_ampl=abs(H3_cheb2);


%filtrul ideal
H3=zeros(size(w3_but));
H3(w3_but <=omega_p3)=1;
H3(w3_but >=omega_s3)=0;

%erori amplitudine fata de filtrul ideal
E_but3=H3_but_ampl-H3;
E_cauer3=H3_cauer_ampl-H3;
E_cheb1_3=H3_cheb1_ampl-H3;
E_cheb2_3=H3_cheb2_ampl-H3;

%norme
n_but3=norm(E_but3,2);
n_cauer3=norm(E_cauer3,2);
n_cheb1_3=norm(E_cheb1_3,2);
n_cheb2_3=norm(E_cheb2_3,2);

fprintf('\nNorme ale erorilor de modul fata de filtrul ideal (Faza 3):\n');
fprintf('Butterworth : %.4e (ordin=%d)\n', n_but3, M3_but);
fprintf('Cauer : %.4e (ordin=%d)\n', n_cauer3, M3_cauer);
fprintf('Cebisev I : %.4e (ordin=%d)\n', n_cheb1_3, M3_cheb1);
fprintf('Cebisev II: %.4e (ordin=%d)\n', n_cheb2_3, M3_cheb2);


%criterul de performanta
M_but3  = M3_but;
M_cau3  = M3_cauer;
M_ch1_3 = M3_cheb1;
M_ch2_3 = M3_cheb2;

M_vec = [M_but3,  M_cau3,  M_ch1_3,  M_ch2_3]; %vectorul cu ordinul Butter,Cauer,Cheb1,Cheb2 (in aceasta ordiine)
E_vec=[n_but3, n_cauer3,n_cheb1_3,n_cheb2_3]; %vectorul cu normele erorilor fata de ideal (tot in aceeasi odine mentionata mai sus)

M_max=max(M_vec); %voi lua maximul din fiecare vector si voi norma 9impart fiecare element al vectorilor la maxim)
E_max=max(E_vec);

M_normat=M_vec/M_max;
E_normat=E_vec/E_max;

%astfel va fi 1 pentru filtrul cu ordinul cel mai mare si 1 pentru filtrul
%cu eroarea cea mai mare

alfa=0.5; %coeficientul de ~importanta~

crit_perf_vector=alfa*(1-E_normat) + (1-alfa)*(1-M_normat); %definitia criteriului de perfomanta (un vector, fiecare element reprezinta crit pt filtrul respectiv)


fprintf('\nCriteriul de performanta (Faza 3):\n');
fprintf('Butterworth : crit_perf = %.4f\n', crit_perf_vector(1));
fprintf('Cauer       : crit_perf = %.4f\n', crit_perf_vector(2));
fprintf('Cebisev I : crit_perf = %.4f\n', crit_perf_vector(3));
fprintf('Cebisev II: crit_perf = %.4f\n', crit_perf_vector(4));

%ordonez filtrelor dupa criteriu de performanta
H_vector={H3_but, H3_cauer, H3_cheb1, H3_cheb2};
M_vector=[M3_but, M3_cauer, M3_cheb1, M3_cheb2];
nume= {'Butterworth','Cauer','Cheby1','Cheby2'};

[~,idx]=sort(crit_perf_vector,'descend');

H1=H_vector{idx(1)};
H2=H_vector{idx(2)};
H3=H_vector{idx(3)};
H4=H_vector{idx(4)};

M1=M_vector(idx(1));
M2=M_vector(idx(2));
M3=M_vector(idx(3));M4=M_vector(idx(4));



H1_name=nume{idx(1)};
H2_name=nume{idx(2)};
H3_name=nume{idx(3)};
H4_name=nume{idx(4)};
crit_perf_vector_sortat=crit_perf_vector(idx);

%fisier pt concurs
omega_p = omega_p3;   % cerinta cere variabila exact cu acest nume

save('CIUREZ_Maria_faza3_concurs.mat', ...
     'omega_p', ...
     'H1','H2','H3','H4', ...
     'M1','M2','M3','M4', ...
     'H1_name','H2_name','H3_name','H4_name');



%------
%reprezentare grafica
figure;

H_sortate={H1,H2,H3,H4};
M_sortate=[M1,M2,M3,M4];
nume_sortate= {H1_name,H2_name,H3_name,H4_name};


for k=1:4
    Hk=H_sortate{k};
    Mk=M_sortate(k);
    nk=nume_sortate{k};
    critk=crit_perf_vector_sortat(k);

    Hk_ampl=abs(Hk);
    Hk_faza=unwrap(angle(Hk));

    subplot(2,4,k);
    plot(w3_but/pi,Hk_ampl,'b', 'LineWidth',1.2); grid on; hold on;

    %verticale + orizotale
    yline(1+Delta_p3,'r--');
    yline(1-Delta_p3,'r--');
    yline(Delta_s3,'g--');
    xline(omega_p3/pi,'k--');
    xline(omega_s3/pi,'k--');

    title(sprintf('%s', nk));
    xlabel('\omega/\pi'); ylabel('|H|');

    subplot(2,4,4+k);
    plot(w3_but/pi, Hk_faza,'m','LineWidth',1.2); grid on;
xlabel('\omega/\pi'); ylabel('Faza [rad]');
    title(sprintf('%s – faza', nk));

end




