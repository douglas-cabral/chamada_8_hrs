figure(2)
subplot(2,3,1)
plot(T,X(:,7))
hold on
xlabel('t [s]')
ylabel('\beta [deg]')

subplot(2,3,2)
plot(T,X(:,8))
hold on
xlabel('t [s]')
ylabel('\phi [deg]')

subplot(2,3,3)
plot(T,X(:,9))
hold on
xlabel('t [s]')
ylabel('p [deg/s]')

subplot(2,3,4)
plot(T,X(:,10))
hold on
xlabel('t [s]')
ylabel('r [deg/s]')

subplot(2,3,5)
plot(T,X(:,11))
hold on
xlabel('t [s]')
ylabel('\psi [deg]')

subplot(2,3,6)
plot(T,X(:,12))
hold on
xlabel('t [s]')
ylabel('y [m]')