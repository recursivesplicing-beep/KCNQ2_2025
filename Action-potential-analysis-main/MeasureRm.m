function [Rm]=MeasureRm(Voltage,Data,Sample_int,Vm)

n_sweeps=5;
St_1=round(5*1000/Sample_int);
End_1=round(20*1000/Sample_int);
St_2=round(56*1000/Sample_int);
End_2=round(71*1000/Sample_int);
Av_Level=zeros(n_sweeps,2);
Rm_array=zeros(n_sweeps,1);
for i=1:n_sweeps
    if (Voltage(i)==Vm || Voltage(i)>-50)
        Rm_array(i)=NaN;
    else
        Interval_1=Data(St_1:End_1,1,i);
        Interval_2=Data(St_2:End_2,1,i);
        Av_Level(i,1)= mean(Interval_1);
        Av_Level(i,2)= mean(Interval_2);
        Rm_array(i)=abs((Voltage(i)-Vm)/(Av_Level(i,2)-Av_Level(i,1)))*1000;
    end
end    

Rm=mean(Rm_array,'omitnan');
end