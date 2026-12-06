figure
subplot(2,3,1)
plot(T,X(:,1))
xlabel('t [s]')
ylabel('V [m/s]')

subplot(2,3,2)
plot(T,X(:,2))
xlabel('t [s]')
ylabel('\alpha [deg]')

subplot(2,3,3)
plot(T,X(:,3))
xlabel('t [s]')
ylabel('q [deg/s]')

subplot(2,3,4)
plot(T,X(:,4))
xlabel('t [s]')
ylabel('\theta [deg]')

subplot(2,3,5)
plot(T,X(:,5))
xlabel('t [s]')
ylabel('h [m]')

subplot(2,3,6)
plot(T,X(:,6))
xlabel('t [s]')
ylabel('x [m]')