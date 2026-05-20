#ifndef MATRIX_H
#define MATRIX_H

#include <locale.h>
#include <iostream>
#include <cmath>
#include <stdexcept>

template <class Element> 
class Vector {
protected: 
	Element* pVector; 
	int iSize;

public:
	Vector(int s = 0) : iSize(s) { 
		pVector = new Element[iSize]; 
	}

	Vector(const Vector& v) { 
		iSize = v.iSize; 
		pVector = new Element[iSize];
		for (int i = 0; i < iSize; i++)
			pVector[i] = v.pVector[i];
	}

	~Vector() { 
			delete[] pVector;
	}

	Vector& operator=(const Vector& v) {
		if (this != &v) { 
			delete[] pVector;
			iSize = v.iSize;
			pVector = new Element[iSize];
			for (int i = 0; i < iSize; i++)
				pVector[i] = v.pVector[i];
		}
		return *this; 
	}

	int GetSize() const { return iSize; } 
	Element& operator[](int i) { return pVector[i]; } 
};

// Структура для базисных переменных
struct Exp {
	double constant; 
	double coeffs[100];
	Exp() {
		constant = 0;
		for (int i = 0; i < 100; i++)
			coeffs[i] = 0;
	}
};


template <class T>
class Matrix : public Vector<Vector <T>> {
public:
	Matrix(int rows, int columns) : Vector<Vector <T>>(rows) {
		for (int i = 0; i < rows; i++)
			this->pVector[i] = Vector<T>(columns);
	}

	int Rows() const { return this->iSize; } 
	int Columns() const { return (this->iSize > 0) ? this->pVector[0].GetSize() : 0; } 

	void Gauss() {
		int n = Rows(); 
		int m = Columns() - 1;

		//поиск максимального элемента
		for (int i = 0; i < std::min(n, m); i++) {
			int maxrow = i;
			for (int k = i + 1; k < n; k++)
				if (std::abs((*this)[k][i]) > std::abs((*this)[maxrow][i]))
					maxrow = k;
			
			//перестановка строк
			for (int j = 0; j <= m; j++) {
				T temp = (*this)[i][j];
				(*this)[i][j] = (*this)[maxrow][j];
				(*this)[maxrow][j] = temp;
			}

			if ((*this)[i][i] == 0) continue;

			for (int k = i + 1; k < n; k++) {
				T f = (*this)[k][i] / (*this)[i][i];
				for (int j = i; j <= m; j++)
					(*this)[k][j] -= f * (*this)[i][j];//обнуляются элементы под ведущими
			}
		}

		int rankA = 0;
		int rankAb = 0;
		for (int i = 0; i < n; i++) {
			bool zero = true;
			for (int j = 0; j < m; j++) {
				if (std::abs((*this)[i][j]) > 0) {
					zero = false;
					break;
				}
			}
			if (zero != true)
				rankA++;
			if (!zero || std::abs((*this)[i][m]) > 0)
				rankAb++;
		}
		if (rankA < rankAb)
			throw std::runtime_error("Система не совместна");

		//данные для хранения информации, базисная переменная или свободная
		Exp* x = new Exp[m];
		bool* basis = new bool[m];
		int* basisRow = new int[m];
		for (int j = 0; j < m; j++) {
			basis[j] = false;
			basisRow[j] = -1;
		}

		//определяем базисные переменные
		for (int i = 0; i < rankA; i++) {
			for (int j = 0; j < m; j++) {
				if (std::abs((*this)[i][j]) > 0) {
					basis[j] = true;
					basisRow[j] = i;
					break;
				}
			}
		}

		for (int j = 0; j < m; j++) {
			if (!basis[j]) {
				x[j].coeffs[j] = 1;
			}
		}

		//обратный ход
		for (int j = m - 1; j >= 0; j--) {
			if (basis[j]) {
				int r = basisRow[j];
				x[j].constant = (*this)[r][m] / (*this)[r][j];
				for (int k = j + 1; k < m; k++) {
					double factor = (*this)[r][k] / (*this)[r][j];
					x[j].constant -= factor * x[k].constant;
					for (int t = 0; t < m; t++)
						x[j].coeffs[t] -= factor * x[k].coeffs[t];
				}
			}
		}



		//вывод результата
		for (int i = 0; i < m; i++) {
			std::cout << "x" << i + 1 << " = ";
			bool printedAnything = false;

			//Печать константы
			if (std::abs(x[i].constant) > 0) {
				std::cout << x[i].constant;
				printedAnything = true;
			}

			//Печать коэффициентов при свободных переменных
			for (int j = 0; j < m; j++) {
				double val = x[i].coeffs[j];
				if (std::abs(val) > 0) {
					if (val > 0) {
						if (printedAnything) 
							std::cout << " + ";
					}
					else
						std::cout << " - ";
					
					double absVal = std::abs(val);
					std::cout << absVal << "t" << j + 1;
					printedAnything = true;
				}
			}

			//Если ничего не напечатали, значит результат 0
			if (!printedAnything) {
				std::cout << "0";
			}
			std::cout << "\n";

		}

		delete[] x; delete[] basis; delete[] basisRow;
	}
};
#endif