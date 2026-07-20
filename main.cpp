#include <Eigen/Dense>
#include <iostream>

int main() {
    Eigen::MatrixXd test = Eigen::MatrixXd::Identity(3, 3);

    std::cout << "Entorno PoC GUE inicializado correctamente" << std::endl;
    std::cout << "Matriz de prueba (Eigen):\n" << test << std::endl;

    return 0;
}
