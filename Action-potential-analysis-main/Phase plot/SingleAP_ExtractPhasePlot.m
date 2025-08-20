function [Peaks] = SingleAP_ExtractPhasePlot(Data,Sample_int,LocAP,Time_ms,Intms,sm,Protocol)
%SingleAP_ExtractPhasePlot(Data,Sample_int,LocAP,Time_ms,Intms,sm,Protocol)
%Use to analyze Ephys current clamp data, with a ms time base
%And Extract AP phase Plot for single AP identified using peakfind

% Initialize variables
%Spikes=zeros(1,5);
FigurePhasePlot=figure;
FigureAP=figure;
Figure2ndDer=figure;

if Protocol==1
% Start of stimulus
% For 500 ms stimulus
    Start_Stim=112.3;
elseif Protocol==2
% Baseline for 100 ms stimulation
    Start_Stim=43.2;
end

% Smooth Data
Datasm=smooth(Data,sm);
%Differentiate Trace
DiffData=diff(Datasm);
% Smooth Derivative
DiffDatasm=smooth(DiffData,sm);
% Do 2nd Derivative
Diff2ndData=diff(DiffDatasm);
% Smooth 2nd Derivative
Diff2ndDatasm=smooth(Diff2ndData,sm);
%Get coordinate indices
pPeak=round(LocAP*1000/Sample_int);
pStart=round((LocAP-Intms)*(1000/Sample_int));
pEnd=round((LocAP+Intms)*(1000/Sample_int));


%Extract Entire AP
n_PointsAP=pEnd-pStart+1;
Peaks=zeros(n_PointsAP,4);
Peaks(:,1)=Datasm(pStart:pEnd);
Peaks(:,2)=Time_ms(pStart:pEnd);
Peaks(:,3)=DiffDatasm(pStart-1:pEnd-1);
Peaks(:,4)=Diff2ndDatasm(pStart-1:pEnd-1);
figure(FigurePhasePlot);
%hold on;
plot(Peaks(:,1),Peaks(:,3));
figure(FigureAP);
plot(Peaks(:,2),Peaks(:,1));

figure(Figure2ndDer);
plot(Peaks(:,2),Peaks(:,4));
%plot(Vm_Thr,DiffVm_Thr,'o');
%plot(Vm_maxDiffVm,maxDiffVm,'+');
%figure(3);
%plot(PeakFall(:,2),PeakFall(:,1));
%if isnan(Vm_Thr)==0
%    Spikes(1,3)=Vm_Thr;
%else
%    Spikes(1,3)=NaN;
%end
%Spikes(1,4)=t_ms_OFF-t_ms_ON;
%Spikes(1,5)=maxDiffVm;
end