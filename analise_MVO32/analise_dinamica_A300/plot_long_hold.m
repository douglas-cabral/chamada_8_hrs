figure(1)
subplot(2,3,1)
plot(T,X(:,1))
hold on
xlabel('t [s]')
ylabel('V [m/s]')

subplot(2,3,2)
plot(T,X(:,2))
hold on
xlabel('t [s]')
ylabel('\alpha [deg]')

subplot(2,3,3)
plot(T,X(:,3))
hold on
xlabel('t [s]')
ylabel('q [deg/s]')

subplot(2,3,4)
plot(T,X(:,4))
hold on
xlabel('t [s]')
ylabel('\theta [deg]')

subplot(2,3,5)
plot(T,X(:,5))
hold on
xlabel('t [s]')
ylabel('h [m]')

subplot(2,3,6)
plot(T,X(:,6))
hold on
xlabel('t [s]')
ylabel('x [m]')