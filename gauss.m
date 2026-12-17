
function [gauss]=gauss(dt,t,D)
 
    g=zeros(1,length(t));
    for i=1:length(t)-1

        a=rand;b=rand;
        g(i)=(-4*D*dt*log(a))^(1/2)*cos(2*pi*b);

    end

    gauss=g;

end