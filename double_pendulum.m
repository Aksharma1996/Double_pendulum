function double_pendulum
    % Initial conditions for 60 and 30
    L1 = 1; L2 = 1; m1 = 0.2; m2 = 0.1; g = 9.81;
    theta1_0 = pi/3; theta2_0 = pi/6; omega1_0 = 0; omega2_0 = 0;
    y0 = [theta1_0; theta2_0; omega1_0; omega2_0];
    dt = 0.0001; T = 100; % Time step and total time

    % Time loop
    N = round(T/dt);
    Y = zeros(4, N); 
    Y(:,1) = y0;
    for i = 1:N-1
        Y(:,i+1) = rk4_step(Y(:,i), dt, L1, L2, m1, m2, g);
    end

    % This will plot the results.
    t = 0:dt:T-dt;
    plot(t, Y(1,:), t,Y(2,:),'r-');
    xlabel('Time (s)'); ylabel('Angle (rad)');
    legend('Theta1','Theta2');
    title('Double Pendulum using RK4 Method');
    
end


function y_next = rk4_step(y, dt, L1, L2, m1, m2, g)
    k1 = pendulumODE(y, L1, L2, m1, m2, g);
    k2 = pendulumODE(y + dt/2 * k1, L1, L2, m1, m2, g);
    k3 = pendulumODE(y + dt/2 * k2, L1, L2, m1, m2, g);
    k4 = pendulumODE(y + dt * k3, L1, L2, m1, m2, g);
    y_next = y + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
end

function dydt = pendulumODE(y, L1, L2, m1, m2, g)
    theta1 = y(1); theta2 = y(2); omega1 = y(3); omega2 = y(4);

    % Here, we implemented the equation of motion for the double pendulum
    dtheta1dt = omega1;
    dtheta2dt = omega2;
    domega1dt = (-sin(theta1-theta2)*(m2*L1*omega1^2*cos(theta1-theta2) + m2*L2*omega2^2) - (g*sin(theta1)*(m1-m2) - m2*sin(theta2)*cos(theta1-theta2)))/L1*(m1+m2*(sin(theta1-theta2)^2)); 
    domega2dt = (sin(theta1-theta2)*((m1+m2)*L1*omega1^2 + m2*L2*omega2^2*cos(theta1-theta2)) + g*(sin(theta1)*(m1+m2)*cos(theta1-theta2) - (m1+m2)*sin(theta2)))/L1*(m1+m2*(sin(theta1-theta2)^2)); 

    dydt = [dtheta1dt; dtheta2dt; domega1dt; domega2dt];
    
end


