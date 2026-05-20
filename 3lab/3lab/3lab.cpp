#include <iostream>
#include <locale.h>
#include "matrix.h"

int main() {
	setlocale(LC_ALL, "Russian");

	try {
		int rows;
		int columns;

		std::cout << "Введите количество строк ";
		if (!(std::cin >> rows) || rows <= 0)
			throw std::runtime_error("Ошибка ввода");

		std::cout << "Введите количество столбцов ";
		if (!(std::cin >> columns) || columns <= 0)
			throw std::runtime_error("Ошибка ввода");

		Matrix<double> A(rows, columns + 1);
		std::cout << "Введите элементы матрицы\n";
		for (int i = 0; i < rows; i++) {
			std::cout << "Строка " << i + 1 << ": ";
			for (int j = 0; j < columns + 1; j++) {
				if (!(std::cin >> A[i][j]))
					throw std::runtime_error("Ошибка ввода");
			}
		}
		A.Gauss();
	}
	catch (const std::exception& e) {
		std::cout << e.what();
	}

	return 0;
}