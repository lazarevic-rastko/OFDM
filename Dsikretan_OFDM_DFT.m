% Skripta za analizu rada OFDM sistema prenosa sa Nc = 16 podkanala
% u uslovima prenosa preko idealnog i frekvencijski-selektivnog radio
% kanala, sa i bez primene ZI (zastitni interval) ili CP (ciklicni prefiks)

clear all
close all
clc

cplx_to_ind = @(x) floor(2/pi*mod(angle(x(:,:)),2*pi))+1; %prelazak sa kompleksnog broja na indeks, QPSK
Mod = 4;
BitSim = 2;  % Broj bita po simbolu    

% Postavke - promenjive
    
    % Definicija modulacije
    Nc = 16;                     % Broj podkanala
        
    % Opis  OFDM sistema - bez zastitnog intervala (ZI) ili ciklicnog prefiksa (CP)
    Nofdmsim = 256000/Nc/BitSim;              % Broj OFDM simbola koji se generisu /Nc???
    
    Vs = 64000/Nc/BitSim;       % Protok simbola po podkanalima
    Ts = 1/Vs;                  % Trajanje simbola bez ZI ili CP
    Todb = Ts/Nc;               % Perioda odabiranja za odbirke kompleksne anvelope na izlazu IDFT
    Vd = Nc*Vs;                 % Protok simbola na ulazu u OFDM modulator  
    Td = 1/Vd;                  % Trajanje simbola na ulazu u OFDM modulator
    Vbit = BitSim*Vd;           % Ukupan bitski protok na ulazu u sistem
    Tbit = 1/Vbit;              % Trajanje bita na ulazu u sistem
    
    % Definicija ZI i CP intervala
    ZIflag = 1;                 % Definicija tipa primenjenog ZI:
                                %   0 - Zastitni interval (samo kasnjenje)
                                %   1 - Ciklicni prefiks
    Ng = 4;                     % Broj odbiraka u okviru ZI/CP
    
    Tcp = Ng*Todb;              % Trajanje CP ili ZI
    Tofdm = Ts + Tcp;           % Period signaliziranja (trajanje OFDM simbola nakon dodavanja ZI/CP)
    Nodbofdm = Nc + Ng;         % Broj odbiraka 
    
    % Definicija L-tap modela Multi-path fading kanala
    Npath = 4;                          % Broju putanja visestruke propagacije
    th = [0 Todb 2*Todb 3*Todb];    % Kasnjenje komponenti visestruke propagacije
    OdnosMP(1:Npath,1) = th./Todb;  % Kasnjenje Multi-path komponenti izrazen u broju odbiraka nakon interpolacije na predaji
    h = comm.RayleighChannel('SampleRate',Todb, ...
                        'PathDelays',th, ...
                        'MaximumDopplerShift',0, ...
                        'AveragePathGains',[0 0 0 0]);

    % Definicija SNR 
    SNRFlag = 1;                % 0-nema suma, 1-jedno pokretanje sa SNR1, 2-vise pokretanja setamo SNR min-step-max
    SNR1 = 2;                  % Definisanje odnosa SNR (dB) za svakli podkanal
    SNR1 = SNR1 + 10*log10(Nc);   % Definisanje odnosa SNR (dB) za ukupan signal  10log10(po_kanalu*Nc)
    SNRmin = -10;
    SNRstep = 1;
    SNRmax = 11;

    % Definicija faznog pomaka (Phase shift)
    PhaseOffsetFlag = 0;
    DeltaTeta = 22.5;           % Definisanje vrednosti faznog pomeraja u STEPENIMA
    
    % Definicija frekvencijskog pomaka (Frequency Offset)
    FreqOffsetFlag = 1;
    DeltaFreqCarrier = 1*0.1/Ts;    % Definisanje vrednosti frekvencijskog pomeraja u odnosu na vrenost 1/Ts

    % Uskopojasna interferencija
    NBIFlag = 0;
    ChNum = 8;

% Definicija konstelcije QPSK signala u 2D (IQ) fazorskoj ravni
% Srednja kvadratna vrednost anvelope signala nakon generisanja je 1

Konstelacija = exp(1i.*[pi/4  3*pi/4 5*pi/4 7*pi/4]);

M = Mod;           % Broj tacaka u konstelaciji za QPSK

% Generisanje informacionih simbola
Nmodsim = Nofdmsim*Nc;                              % Broj informacionih simbola koje treba generisati
IndInfSym(1:Nmodsim) = randi([1 M],Nmodsim,1);      % Slucajno generisani indeksi (redni broj simbola u konstelaciji) za informacione simbole
                                                    % za generisanje potrebnog broja modulisanih simbola za Nofdmsim

% Modulacija
InfSym(1:Nmodsim) = Konstelacija(IndInfSym(1:Nmodsim));     % Slucajno generisanje inofrmacionih simbola (direktno se generisu simboli a ne biti)

% Petlja u predajniku po OFDM simbolima - Serijsko-Paralelna konvezija,proracun IDFT, dodavanje ZI/CP i paralelno-serijska konverzija

Tx_Output(1:Nodbofdm*Nofdmsim) = zeros(Nodbofdm*Nofdmsim,1);           % Odbirci kompleksne anvelope sa dodatim ZI/CP - postavljanje na nulu
IDFTinput = zeros(Nofdmsim,Nc);
IDFToutput = zeros(Nofdmsim,Nc);
for iii = 1:Nofdmsim
    IDFTinput(iii,1:Nc) = InfSym(1+(iii-1)*Nc:iii*Nc);  % Serijsko-Paralelna konverzija
    IDFToutput(iii,1:Nc) = ifft(IDFTinput(iii,1:Nc),Nc);                                    % Proracun IDFT
    Tx_Output(1+(iii-1)*Nodbofdm+Ng:iii*Nodbofdm) = IDFToutput(iii,1:Nc);                   % Paralelno-Serijska za informacione odbirke kompleksne anvelope
    if ZIflag  == 0
        Tx_Output(1+(iii-1)*Nodbofdm:(iii-1)*Nodbofdm+Ng) = zeros(Ng,1);                        % Dodavanje - Zastitni interval
    else
        Tx_Output(1+(iii-1)*Nodbofdm:(iii-1)*Nodbofdm+Ng) = IDFToutput(iii,(Nc-Ng+1):Nc);       % Dodavanje - Ciklicni prefiks
    end    
end
% Uticaj kanala
h_vector(1:Nodbofdm,1) = zeros(Nodbofdm,1);                     % Kanal se postavlja na nulu
H(1,1:Nc) = zeros(1,Nc);                                        % Frekvencijski odziv za podkanale se postavlja na nulu
Teta = zeros(Npath,Nc);
for jjj = 1:Npath
    h_vector(OdnosMP(jjj)+1,1) = h(jjj);                        % Dodavanje j-tog koeficijenta kanala
    Teta(jjj,1:Nc) = 2*pi*(0:Nc-1)*th(jjj)/Ts;                  % Proracun faznog pomeraja za j-ti path i sve podkanale
    H(1,1:Nc) = H(1,1:Nc) + h(jjj)*exp(-1i*Teta(jjj,1:Nc));      % Proracun frekvencijskog odziva kanala za potrebe ekvalizacije u prijemniku
end  

OutputMPF = conv(Tx_Output,h_vector);                               % Proracun signala na izlazu kanala - konvolucija
Rx_Input_1(1:Nodbofdm*Nofdmsim) = OutputMPF(1:Nodbofdm*Nofdmsim);   % Definisanje ulaza u prijemnik (odbacuje se deo koji pripada narednom Nsim+1 simbolu)


SNRaxis = SNRmin+10*log10(Nc):SNRstep:SNRmax+10*log10(Nc);
meanBER = zeros(1,length(SNRaxis));
num = 0;
for SNR = 0.5*SNRFlag*(SNRFlag-1)*SNRmin:SNRstep:0.5*SNRFlag*(SNRFlag-1)*SNRmax
    num = num + 1;
    % Dodavanje suma
    if SNRFlag == 2
        SNR1 = SNR + 10*log10(Nc);
        Rx_Input(1:Nodbofdm*Nofdmsim) = awgn(Rx_Input_1(1:Nodbofdm*Nofdmsim),SNR1,'measured');
    elseif SNRFlag == 1
        Rx_Input(1:Nodbofdm*Nofdmsim) = awgn(Rx_Input_1(1:Nodbofdm*Nofdmsim),SNR1,'measured');   % Dodavanje kompleksnog AWGN - Gauss-ov proces u 2D
    else
        Rx_Input(1:Nodbofdm*Nofdmsim) = Rx_Input_1(1:Nodbofdm*Nofdmsim);
    end
    
    % Dodavanje NBI
    if NBIFlag == 1
    
        NBI(1:Nmodsim/32) = randi([1 M],Nmodsim/32,1);
        NBI = Konstelacija(NBI);
        
        RollOff = 1;                                        % Faktor zaobljenja ako se koristi
        FilterSpan = 6;                                     % Dužina impulsnog odziva filtra u simbolima
        rrcFilter = rcosdesign(RollOff, FilterSpan, 2*Nodbofdm,'normal');
        NBIShaped = upfirdn(NBI, rrcFilter, 2*Nodbofdm);
        NBIShaped = NBIShaped(1:length(Rx_Input));          % Izoblicavanje signala koji modeluje NBI
    
        Carrier(1:length(NBIShaped)) = exp(1i*2*pi*(ChNum-1)/Ts*Todb*(0:length(NBIShaped)-1));
        NBIShaped = NBIShaped.*Carrier;                     % Modulisanje signala koji modeluje NBI 
    
        Rx_Input = Rx_Input + NBIShaped;
    end
    
    % Dodavanje faznog pomaka (Phase shift)
    if PhaseOffsetFlag == 1
        Rx_Input(1:Nodbofdm*Nofdmsim) = Rx_Input(1:Nodbofdm*Nofdmsim).*exp(1i*toRadians("degrees",DeltaTeta));     % Dodavanje faznog pomeraja
    end
    
    % Dodavanje frekvencijskog pomaka (Frequency Offset)
    if FreqOffsetFlag == 1
        % Dodavanje pomeraja faze usled neusaglasenosti (Freq. Offset-a) lokalnog nosioca - linerano raste sa rednim brojem odbirka 
        Rx_Input(1:Nodbofdm*Nofdmsim) = Rx_Input(1:Nodbofdm*Nofdmsim).*exp(1i*2*pi*Todb*DeltaFreqCarrier*(1:Nodbofdm*Nofdmsim));   
    end
    
    % Odbacicanje (Discard) ZI/CP, Serijsko-Paralelna konverzija, proracun
    % izlaznih simbola i Pralelno-Serijska konverzija
    
    DFTinput(1:Nofdmsim,1:Nc) = zeros(Nofdmsim,Nc);                             % Odbirci kompleksne anvelope sa dodatim ZI/CP
    DFToutput(1:Nofdmsim,1:Nc) = zeros(Nofdmsim,Nc);
    for iii = 1:Nofdmsim
        DFTinput(iii,1:Nc) = Rx_Input(1+(iii-1)*Nodbofdm+Ng:iii*Nodbofdm);      % Odbacuje se ZI/CP
        DFToutput(iii,1:Nc) = fft(DFTinput(iii,1:Nc),Nc);                       % Proracun DFT
        Rx_InfSym(1+(iii-1)*Nc:iii*Nc) = DFToutput(iii,1:Nc)./H(1:Nc);          % Paralelno-Serijska konverzija i ekvalizacija
    end
    
    % Za procenu verovatnoce greske po kanalima mozemo porediti IDFTinput i DFToutput
    IDFTinput_ind = cplx_to_ind(IDFTinput);
    DFToutput_ind = cplx_to_ind(DFToutput./H(1:Nc));
    
    wrongBitsNum = 2- abs(abs(IDFTinput_ind-DFToutput_ind)-2);    %cista matematika, a za slucaj Grejevog kodiranja
    Err = zeros(Nc,1);
    for i=1:Nc
        Err(i) = sum(wrongBitsNum(:,i))/(2*length(wrongBitsNum(:,i)));
    end
    t = 1:Nc;
    ErrMean = mean(Err);
    meanBER(num) = meanBER(num) + ErrMean;
end

% Prikaz verovatnoca greske po bitu po podkanalima
figure(17)
if SNRFlag ~= 2
    bar(t,Err) %bar(1:10,'FaceColor','red')
    hold on
    yline(ErrMean);
    title('Udeo pogresno prenetih bita u i-tom podkanalu')
else
    bar(SNRaxis,meanBER,'FaceColor', [0.3010 0.7450 0.9330])
    hold on
    SNRthaxis = SNRmin+10*log10(Nc):SNRstep/100:SNRmax+10*log10(Nc);
    SNRabs = 10.^(SNRthaxis/10);
    QPSK_BER = 1.5*power(SNRabs*2*pi,-0.5).*exp(-SNRabs./2);

    plot(SNRthaxis, QPSK_BER, 'Color', 'r', 'LineWidth', 1);
    legend('BER za ODFM za SNR-ove','Teorijski BER za konvencionalnu QPSK')
    xlabel('SNR [dB]')
    ylabel('P_{b}')
    title('Poredjenje BER-a za  OFDM sistem i konvencionalni QPSK prenos')
    
end
%%
symb_num = 128; % da bi mi najvise 64 simbola crtao u svakom kanalu, ako hocu sve onda samo koristim Nofdmsim
if symb_num > Nofdmsim
    symb_num = Nofdmsim;
end
for jjj = 1:Nc
    for iii = 1:symb_num
        figure(jjj)
        title('Poslati (crveni) i detektovani (plavi) simboli nakon ekvalizacije')
        plot(real(IDFTinput(iii,jjj)),imag(IDFTinput(iii,jjj)),'ro')
        hold on
        plot(real(Rx_InfSym((iii-1)*Nc+jjj)),imag(Rx_InfSym((iii-1)*Nc+jjj)),'bx')
    end
end

% Normalizacija grafika
maximum(1:Nc,1) = zeros(Nc,1);
for kkk = 1:Nc
    maximum(kkk,1) = max(max(abs(real(Rx_InfSym(1:Nc:length(Rx_InfSym)-1)))),max(abs(imag(Rx_InfSym(1:Nc:length(Rx_InfSym)-1)))));
    figure(kkk)
    xlim([-maximum(kkk,1)-0.1 maximum(kkk,1)+0.1]);
    ylim([-maximum(kkk,1)-0.1 maximum(kkk,1)+0.1]);
end

'Moduo frekvencijskog odziva za podkanale';
abs(H)