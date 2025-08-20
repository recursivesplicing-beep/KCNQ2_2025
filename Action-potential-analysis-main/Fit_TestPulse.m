function [Rm_step, Results] = Fit_TestPulse()
%ExportSweep_Time Use to Export Ephys Voltage or current clamp data, together with a
%ms time base

FileName=uigetfile('*.abf','Select a File');
%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
n_points=size(Data,1);
t=1:n_points;
Time_ms=t*Sample_int/1000;
Time_ms=Time_ms.';
Coefs=cell(n_sweeps,2);
Rm_step=zeros(n_sweeps,1);
Rs_step=zeros(n_sweeps,2);
Tau_step=zeros(n_sweeps,2);
start_t_ms=5.88;
end_t_ms=40.88;
start_t_Pt=round(start_t_ms*1000)/Sample_int;
end_t_Pt=round(end_t_ms*1000)/Sample_int;
Base_st_Pt=start_t_Pt-round(3000/Sample_int);
Base_end_Pt=start_t_Pt-10;
Step_st_Pt=end_t_Pt-round(5000/Sample_int);
Step_end_Pt=end_t_Pt-10;
Fitend_st_Pt=start_t_Pt+round(10000/Sample_int);
Fitend_end_Pt=end_t_Pt+round(7000/Sample_int);
FigureOn=figure;
FigureOff=figure;
Vm=-60;
for i=1:n_sweeps
   Sw=Data(:,:,i);
   V=-75+5*(i-1);
   if V~=Vm
      V=V-Vm;
      Hold=mean(Sw(Base_st_Pt:Base_end_Pt));
      Step=mean(Sw(Step_st_Pt:Step_end_Pt));
      SwFitSt=Sw(start_t_Pt:Fitend_st_Pt)-Step;
      T_FitSt=Time_ms(start_t_Pt:Fitend_st_Pt)-start_t_ms;
      SwFitEnd=Sw(end_t_Pt:Fitend_end_Pt)-Hold;
      T_FitEnd=Time_ms(end_t_Pt:Fitend_end_Pt)-end_t_ms;
      FitMst=fit(T_FitSt,SwFitSt,'exp2');
      FitMEnd=fit(T_FitEnd,SwFitEnd,'exp2');
      Coefs{i,1}=coeffvalues(FitMst);
      Coefs{i,2}=coeffvalues(FitMEnd);
      AmpOn=Coefs{i,1}(1,1)+Coefs{i,1}(1,3);
      AmpOff=Coefs{i,2}(1,1)+Coefs{i,2}(1,3);
      % in MOhms (mV/pA)
      if abs(V)>5   
        Rm_step(i,1)=1000*V/(Step-Hold);
      else
        Rm_step(i,1)=NaN;
      end
      Rs_step(i,1)=1000*V/(AmpOn+Step-Hold);
      Rs_step(i,2)=-1000*V/(AmpOff+Step-Hold);
      % in ms (1/Coef)
      Tau_step(i,1)=-1/(((Coefs{i,1}(1,2)*Coefs{i,1}(1,1))+(Coefs{i,1}(1,4)*Coefs{i,1}(1,3)))/AmpOn);
      Tau_step(i,2)=-1/(((Coefs{i,2}(1,2)*Coefs{i,2}(1,1))+(Coefs{i,2}(1,4)*Coefs{i,2}(1,3)))/AmpOff);
      figure(1);
      hold on;
      plot(FitMst,T_FitSt,SwFitSt);
      figure(2);
      hold on;
      plot(FitMEnd,T_FitEnd,SwFitEnd);
   else
       Rm_step(i,1)=NaN;
       Rs_step(i,:)=NaN;
       Tau_step(i,:)=NaN;
   end    
end
hold off;
% in MOhm
Rm=mean(Rm_step,'omitnan');
Rs=mean(Rs_step,'omitnan');

% in ms
Tau=mean(Tau_step,'omitnan');
% in pF
Cm=1000*Tau/Rs;
% Collecting the Results Table
Rs=mean(Rs);
Results=table(Rm,Cm,Rs);
end