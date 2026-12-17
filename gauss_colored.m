
function [gauss]=gauss_colored(dt,t,D,m)

    c=rand;d=rand;
    %a=rand(1,length(t));b=rand(1,length(t));
    xi=zeros(1,length(t));
    xi(1)=(-2*D*m*log(c))^(1/2)*cos(2*pi*d);
    g=zeros(1,length(t));
    for i=1:length(t)-1
        
        a=rand;b=rand;
        g(i)=(-4*D*dt*log(a))^(1/2)*cos(2*pi*b);
        xi(i+1)=xi(i)+dt*(-m*xi(i))+m*g(i);

    end

    gauss=xi;

end
