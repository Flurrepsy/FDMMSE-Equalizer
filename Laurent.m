%%Generate Laurent pulses from data sequence
T = 1/fc; 
B = BT / T;
%B = 1;
%Precoding of data


%Generate a_tilde
a_til0 = ones(1, length(uwAndData));
a_til1 = ones(1, length(uwAndData));

referenceSymbols = [1, 1];
for i = 1:nOfBlocks
        for k = 1:(length(uwAndData(i, :))+2)
            if k<=1
                a_til0(i, k) = 1j * uwAndData(i,k) * referenceSymbols(k);% * referenceSymbols(k);
                a_til1(i, k) = 1j * uwAndData(i,k) * referenceSymbols(k);  
            elseif k <= 2
                a_til0(i, k) = 1j * uwAndData(i, k) * a_til0(i, k-1);
                a_til1(i, k) = 1j * uwAndData(i,k) * referenceSymbols(k);             
            elseif k <= length(uwAndData(i, :))
                a_til1(i, k-2) = 1j * uwAndData(i, k-2) * a_til0(i, k-2); %a_til0(i, k-2);
                a_til0(i, k) = 1j * uwAndData(i, k) * a_til0(i, k-1);
            else           
                a_til1(i, k-2) = 1j * uwAndData(i, k-2) * a_til0(i, k-2); %a_til0(i, k-2);
            end
        end
end
ai0 = ones(1, length(uwAndData)/2);
aq0 = ones(1, length(uwAndData)/2);
ai1 = ones(1, length(uwAndData)/2);
aq1 = ones(1, length(uwAndData)/2);
for i = 1:nOfBlocks
     for k = 1:length(uwAndData(i, :))
        ai0(i, :) = a_til0(i, 2:2:end);
        aq0(i, :) = a_til0(i, 1:2:end);
        ai1(i, :) = a_til1(i, 1:2:end);        
        aq1(i, :) = a_til1(i, 2:2:end);
     end
end

%Sampling points
smpTime = -(L * T/2):T/ovrsmp:(L * T / 2);
smpTime = smpTime(1:end-1) + (T / ovrsmp/2);

%Gaussian pulse generation
gGaussian = (1 / 2*Tb) * (qfunc(2*pi*B*Tb/sqrt(log(2))*(smpTime/Tb -T/2))-qfunc(2*pi*B*Tb/sqrt(log(2))*(smpTime/Tb+ T / 2)));
gGaussian = gGaussian / sum(gGaussian) * pi / 2;

%Integration of g
%qGaussian = ones(1, length(gGaussian));
for i = 1:size(gGaussian, 2)
    qGaussian(i) = sum(gGaussian(1:i));
end

%Generalized phase pulse function
%psi = ones(1, length(qGaussian));

for i = 1:length(qGaussian) 
    psi(i) = qGaussian(i);  
end

%psi = qGaussian;

for i = (length(qGaussian)+1):(2*length(qGaussian)-1)
    psi(i) =h*pi - qGaussian(i-(length(qGaussian)-1));
end
%psi(end:end+5 * length(qGaussian)) = 1;
%Sn
%S0 = ones(1, length(psi));
for i = 1:length(psi)
    S0(i) = sin(psi(i))/sin(pi*h);       
end
%S0 = sin(psi)/sin(pi*h);

%S1 = S0(2:2:end);
%S2 = S0(3:3:end);
%S3 = S0(4:4:end);
%S4 = S0(5:5:end);
%S5 = S0(6:6:end);

%Construct pulses Cn With Sn

C0 = S0(1:end-(ovrsmp*(L-1)));
for i = 1:L-1;
    C0 = C0 .* S0((1 + i*ovrsmp):end-(ovrsmp*(L - 1 - i)));
end

%C1 = S0*S2*S3*S5
C1 = S0(1:end-(ovrsmp*(L+1)));
C1 = C1 .* S0((1 + 2*ovrsmp):end-(ovrsmp*(L+1 - 1 - 1)));
C1 = C1 .* S0((1 + 3*ovrsmp):end-(ovrsmp*(L+1 - 1 - 2)));
C1 = C1 .* S0((1 + 5*ovrsmp):end-(ovrsmp*(L+1 - 1 - 4)));

%Upsample pseudosymbols
ai0Up = zeros(1, length(ai1)*ovrsmp);
ai1Up = zeros(1, length(ai1)*ovrsmp);
aq0Up = zeros(1, length(ai1)*ovrsmp);
aq1Up = zeros(1, length(ai1)*ovrsmp);
for k = 1:nOfBlocks
    ai0Up(k, :) = upsample(ai0(k, :), ovrsmp);
    ai1Up(k, :) = upsample(ai1, ovrsmp);
    aq0Up(k, :) = upsample(aq0, ovrsmp);
    aq1Up(k, :) = upsample(aq1, ovrsmp);
end
%Filter pseudosymbols through Gaussian pulses and construct GMSK signal

%I0 = filter(C0, 1, ai0Up);
%Q0 = filter(C0, 1, aq0Up);
%I1 = filter(C1, 1, ai1Up);
%Q1 = filter(C1, 1, aq1Up);

%%GMSK signal using a tilde
%Upsample a tilde to match Gaussian filter
aTil0Up = upsample(a_til0, ovrsmp);
aTil1Up = upsample(a_til1, ovrsmp);

%Filter a tildes to construct GMSK signal
sGMSK = (filter(C0, 1, aTil0Up) + filter(C1, 1, aTil1Up));



%Plot
if plotSpectra == 1
    transmission;
    phaseGMSK = unwrap(angle(sGMSK(3.5*ovrsmp:end)));
    phaseSymbols = phaseGMSK(ovrsmp:ovrsmp:end);
    spectrumGMSK = 10*log10(abs(fftshift(fft(sGMSK(4*ovrsmp:end))))/length(sGMSK(4*ovrsmp:end)));
    spectrumMod= 10*log10(abs(fftshift(fft(modulatedSignal)))/length(modulatedSignal));
    xlim([0,length(modulatedSignal)])
    %ylim([-35, -5])
    %plot(unwrap(angle((sqrt(2 * Eb / Tb)*modulatedSignal))))
    hold on
    plot(phaseGMSK, 'LineWidth', lineWidth)
    set(gca, 'XTick', 0:ovrsmp:length(sGMSK))
    set(gca, 'XTickLabel', 0:length(sGMSK)/ovrsmp)
    
    yLabels = ["-\pi", "-\pi/2", 0, "\pi/2", "\pi"];
    set(gca, 'YTick', -pi:pi/2:pi)
    set(gca, 'YTickLabel', yLabels)
    ylim([min(phaseGMSK)-1, max(phaseGMSK)+1])
    grid on
    xlabel('$T_{s}$', 'Interpreter', 'latex')
    ylabel('Radians ($\pi$)', 'Interpreter', 'latex')

    figure
    plot(abs(sGMSK(3.5*ovrsmp:end)), 'LineWidth', lineWidth)
    set(gca, 'XTick', 0:ovrsmp:length(sGMSK))
    set(gca, 'XTickLabel', 0:length(sGMSK)/ovrsmp)
    ylim([0.99, 1])
    xlim([0, length(sGMSK)-3.5*ovrsmp])
     xlabel('$T_{s}$', 'Interpreter', 'latex')
     ylabel('Signal Power')
    grid on
    
    figure   
    plot(spectrumGMSK)
    hold on
    %plot(spectrumMod)
    grid on

end