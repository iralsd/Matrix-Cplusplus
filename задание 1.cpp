#include <vector>
#include <iostream>
using namespace std;

class Rational
{
public:
    long long numerator, denominator;


    Rational(long long numerator, long long denominator) : numerator(numerator), denominator(denominator) {}
    Rational() : numerator(0), denominator(1) {}
    Rational(int zn) : numerator(zn), denominator(1) {}
    //НОД
    long long gcd(long long a, long long b){
        if (b == 0) { return a; }
        return gcd(b, a % b);//делит пока не равна нулю
    }

    long long g = gcd(numerator, denominator);

    Rational normalize() const{

        return Rational(numerator / g, denominator / g);
    }


    Rational operator+(const Rational& other) const{
        return Rational(numerator * other.denominator + other.numerator * denominator, denominator * other.denominator).normalize();
    }
    Rational& operator+=(const Rational& other){
        numerator = numerator * other.denominator + other.numerator * denominator;
        denominator = denominator * other.denominator;
        return *this;
    }

    friend Rational operator*(const Rational& lhs, const Rational& rhs) {
        return Rational(lhs.numerator * rhs.numerator, lhs.denominator * rhs.denominator).normalize();
    }


    Rational operator-(const Rational& rhs) const {
        return Rational(this->numerator * rhs.denominator - this->denominator * rhs.numerator, this->denominator * rhs.denominator).normalize();
    }

    friend Rational operator/(const Rational& lhs, const Rational& rhs) {
        if (rhs.numerator == 0) {
            throw invalid_argument("Попытка деления на ноль.");
        }
        // Убедитесь, что результат деления также нормализован
        return Rational(lhs.numerator * rhs.denominator, lhs.denominator * rhs.numerator).normalize();
    }

    Rational& operator/=(const Rational& other) {
        // Предполагается, что у вас есть функция для нормализации дроби после операции
        this->numerator *= other.denominator;
        this->denominator *= other.numerator;
        return *this;
    }

    Rational& operator-=(const Rational& other) {
        this->numerator = this->numerator * other.denominator - this->denominator * other.numerator;
        this->denominator = this->denominator * other.denominator;

        return *this;
    }

    friend ostream& operator<<(ostream& os, const Rational& r){
        return os << r.numerator << "/" << r.denominator;
    }

    // Оператор равенства
    bool operator==(const Rational& other) const {
        return this->numerator == other.numerator && this->denominator == other.denominator;
    }

    // Оператор неравенства
    bool operator!=(const Rational& other) const {
        return !(*this == other);
    }

    Rational operator-() const {
        return Rational(-numerator, denominator);
    }

};

template <unsigned M, unsigned N, typename Field = Rational>
class Matrix
{
    vector<vector<Field>> data;

public:
    Matrix() : data(M, vector<Field>(N)) {}
    Matrix(unsigned m, unsigned n) : data(m, vector<Field>(n)) {}
    Matrix(const initializer_list<initializer_list<Field>>& values){
        auto row_it = values.begin();//ряд в "массиве"      авто нужен чтоб автоматически определять тип данных
        for (unsigned int i = 0; i < M; i++, row_it++) {
            auto line_it = row_it->begin();//строка в "массиве"
            for (unsigned int j = 0; j < N; j++, line_it++) {

                if (line_it != row_it->end()) {
                    data[i][j] = *line_it;
                }
                else{

                    data[i][j] = Field(0);
                }
            }
        }
    }
    Field get(unsigned row, unsigned line) const {
        return data[row][line];
    }

    void set(unsigned row, unsigned line, Field value) {
        data[row][line] = value;
    }

    Matrix operator+(const Matrix& other) const {
        Matrix result;
        for (unsigned row = 0; row < M; row++) {
            for (unsigned line = 0; line < N; line++) {
                result.set(row, line, data[row][line] + other.get(row, line));
            }
        }
        return result;
    }

    Matrix operator-(const Matrix& other) const {
        Matrix result;
        for (unsigned row = 0; row < M; row++) {
            for (unsigned line = 0; line < N; line++) {
                result.set(row, line, data[row][line] - other.get(row, line));
            }
        }
        return result;
    }

    Matrix operator*(const Matrix& other) const {
        Matrix result;
        for (unsigned row = 0; row < M; row++) {
            for (unsigned line = 0; line < N; line++) {
                Field sum = 0;
                for (unsigned k = 0; k < N; k++) {
                    sum = sum + data[row][k] * other.get(k, line);
                }
                result.set(row, line, sum);
            }
        }
        return result;
    }

    bool operator==(const Matrix& other) const {
        if (M != other.M || N != other.N) {
            return false;
        }
        for (unsigned row = 0; row < M; row++) {
            for (unsigned line = 0; line < N; line++) {
                if (data[row][line] != other.get(row, line)) {
                    return false;
                }
            }
        }
        return true;
    }

    bool operator!=(const Matrix& other) const {
        return !(*this == other);
    }

    Matrix& operator+=(const Matrix& other) {
        *this = *this + other;
        return *this;
    }

    Matrix& operator-=(const Matrix& other) {
        *this = *this - other;
        return *this;
    }

    Matrix& operator*=(const Matrix& other) {
        *this = *this * other;
        return *this;
    }

    Matrix& operator*=(Field scalar) {
        *this = *this * scalar;
        return *this;
    }

    bool tr = false;
    Matrix<N, M, Field> transposed()
    {

        Matrix<N, M, Field> result;
        for (unsigned row = 0; row < M; row++) {
            for (unsigned line = 0; line < N; line++) {
                result.set(line, row, data[row][line]);
            }
        }

        return result;
    }

    Field trace() const
    {
        if (M != N) {
            throw invalid_argument("Trace is only defined for square matrices");
        }
        Field result = 0;
        for (unsigned i = 0; i < M; i++) {
            result += data[i][i];
        }
        return result;
    }
    //Методы getRow(unsigned) и getlineumn(unsigned), возвращающие std::vector<Field>из соответствующих значений.
    vector<Field> getRow(unsigned row) const {
        if (row >= M)
        {
            throw invalid_argument("Invalid row index");
        }
        return data[row];
    }

    vector<Field> getlineumn(unsigned line) const {
        if (line >= N) {
            throw invalid_argument("Invalid lineumn index");
        }
        vector<Field> result(M);
        for (unsigned row = 0; row < M; row++) {
            result[row] = data[row][line];
        }
        return result;
    }

    Field& operator[](unsigned row) {
        if (row >= M) {
            throw invalid_argument("Invalid row index");
        }
        return data[row];
    }

    const Field& operator[](unsigned row) const {
        if (row >= M) {
            throw invalid_argument("Invalid row index");
        }
        return data[row];
    }
    Field& operator()(unsigned row, unsigned line) {
        if (row >= M || line >= N) {
            throw invalid_argument("Invalid indices");
        }
        return data[row][line];
    }

    const Field& operator()(unsigned row, unsigned line) const {
        if (row >= M || line >= N) {
            throw invalid_argument("Invalid indices");
        }
        return data[row][line];
    }
    // вспомогательный метод для вычисления определителя
    Field determinant(const vector<vector<Field>>& mat) const {
        if (mat.size() == 1) {
            return mat[0][0];
        }
        else if (mat.size() == 2) {
            return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0];
        }
        else
        {
            Field det = 0;
            int sign = 1;
            for (unsigned int i = 0; i < mat.size(); i++) {
                // получаем минор матрицы
                vector<vector<Field>> minor;
                for (unsigned int j = 1; j < mat.size(); j++) {
                    vector<Field> row;
                    for (unsigned int k = 0; k < mat.size(); k++) {
                        if (k != i) {
                            row.push_back(mat[j][k]);
                        }
                    }
                    minor.push_back(row);
                }

                det += sign * mat[0][i] * determinant(minor);
                sign = -sign;
            }
            return det;
        }
    }
    //Метод det(), возвращающий определитель матрицы
    Field det() const {
        if (M != N) {
            throw invalid_argument("Determinant is only defined for square matrices");
        }
        if (M == 1) {
            return data[0][0];
        }
        else if (M == 2) {
            return data[0][0] * data[1][1] - data[0][1] * data[1][0];
        }
        else
        {
            return determinant(data);
        }
    }
    // вспомогательный метод для приведения матрицы к ступенчатому виду
    void to_row_echelon_form(vector<vector<Field>>& mat) const {
        unsigned int lead = 0;
        for (unsigned int r = 0; r < mat.size(); r++) {
            if (lead >= mat[r].size()) break;
            unsigned int i = r;
            while (mat[i][lead] == 0) {
                i++;
                if (i == mat.size()) {
                    i = r;
                    lead++;
                    if (lead == mat[r].size()) return;
                }
            }
            swap(mat[i], mat[r]);
            Field lv = mat[r][lead];
            for (unsigned int j = 0; j < mat[r].size(); j++) mat[r][j] /= lv;
            for (unsigned int i = 0; i < mat.size(); i++) {
                if (i != r) {
                    lv = mat[i][lead];
                    for (unsigned int j = 0; j < mat[r].size(); j++) {
                        mat[i][j] -= lv * mat[r][j];
                    }
                }
            }
            lead++;
        }
    }
    unsigned rank() const {
        vector<vector<Field>> temp = data;
        to_row_echelon_form(temp);
        unsigned rank = 0;
        for (const auto& row : temp) {
            for (const auto& elem : row) {
                if (elem != 0) {
                    rank++;
                    break;
                }
            }
        }
        return rank;
    }
    Matrix<M, N, Field> inverted() const {
        if (M != N) {
            throw invalid_argument("Inverse is only defined for square matrices.");
        }

        //ищем определитель
        Field det = this->det();

        //проверяем если он равен нулю то значит что обратная матрица невозможно
        if (det == Field(0))
        {
            throw invalid_argument("Matrix is singular and cannot be inverted.");
        }
        Matrix<M, N, Field> adjugate;
        for (unsigned i = 0; i < M; i++) {
            for (unsigned j = 0; j < N; j++) {

                vector<vector<Field>> minor;
                for (unsigned row = 0; row < M; row++) {
                    if (row == i) continue;
                    vector<Field> minorRow;
                    for (unsigned line = 0; line < N; line++) {
                        if (line == j) continue;
                        minorRow.push_back(data[row][line]);
                    }
                    minor.push_back(minorRow);
                }

                Field minorDet = determinant(minor);
                Field cofactor = ((i + j) % 2 == 0 ? minorDet : -minorDet);
                adjugate.set(j, i, cofactor);
            }
        }

        // делим матрицу алгебраических дополнений на определитель
        for (unsigned i = 0; i < M; i++) {
            for (unsigned j = 0; j < N; j++) {
                 adjugate.set(i, j, adjugate.get(i, j) / det);
            }
        }

        return adjugate;
    }
    //Методы inverted() и invert() — вернуть обратную матрицу и обратить данную матрицу.
    void invert() {
        *this = this->inverted();
    }

    void print() const{
        if (tr){
            for (unsigned row = 0; row < N; row++){
                for (unsigned line = 0; line < M; line++){
                    cout << data[row][line] << " ";
                }
                cout << endl;
            }
        }
        else{
            for (unsigned row = 0; row < M; row++){
                for (unsigned line = 0; line < N; line++){
                    cout << data[row][line] << " ";
                }
                cout << endl;
            }
        }
    }
};


template <int N>
class Finite {
    int value;

public:
    Finite(int value) : value(value% N) {}

    int get() const {
        return value;
    }

    Finite operator+(const Finite& other) const {
        return Finite(value + other.value);
    }

    Finite operator-(const Finite& other) const {
        return Finite(value - other.value);
    }

    Finite operator*(const Finite& other) const {
        return Finite(value * other.value);
    }

    bool operator==(const Finite& other) const {
        return value == other.value;
    }

    bool operator!=(const Finite& other) const {
        return value != other.value;
    }

    void print() const {
        cout << value << endl; 
    }
};


int main()
{
    setlocale(LC_ALL, "ru");

    cout << "класс Finite: " << '\n';
    Finite<7> a(10);  // a = 10 mod 7 = 3
    Finite<7> b(5);   // b = 5 mod 7 = 5

    cout << "a = "; a.print();
    cout << "b = "; b.print();
    cout << '\n';

    cout << "a + b = " << (a + b).get() << '\n';  // 8 mod 7 = 1
    cout << "a - b = " << (a - b).get() << '\n';  // 2 mod 7 = 2
    cout << "a * b = " << (a * b).get() << '\n';  // 15 mod 7 = 1
    cout << '\n';

    cout << "класс Matrix: " << '\n';
    Matrix<2, 2> m1;
    Matrix<2, 2> m2;

    m1.set(0, 0, Rational(1, 2));
    m1.set(0, 1, Rational(1, 4));
    m1.set(1, 0, Rational(1, 3));
    m1.set(1, 1, Rational(2, 5));

    cout << "m1 = " << '\n';
    m1.print();
    cout << '\n';


    m2.set(0, 0, Rational(1, 3));
    m2.set(0, 1, Rational(1, 5));
    m2.set(1, 0, Rational(1, 4));
    m2.set(1, 1, Rational(1, 6));

    cout << '\n';
    cout << "m2 = " << '\n';
    m2.print();
    cout << '\n';

    cout << "m1 + m2 = " << '\n';
    Matrix<2, 2> m3 = m1 + m2;
    m3.print();
    cout << '\n';

    cout << "m1 - m2 = " << '\n';
    Matrix<2, 2> m4 = m1 - m2;
    m4.print();
    cout << '\n';

    cout << "m1 * m2 = " << '\n';
    Matrix<2, 2> m5 = m1 * m2;
    m5.print();
    cout << '\n';

    cout << "ДОПОЛНИТЕЛЬНАЯ МАТРИЦА: " << '\n';
    Matrix<2, 2, Rational> matrix;
    matrix.set(0, 0, Rational(1));
    matrix.set(0, 1, Rational(2));
    matrix.set(1, 0, Rational(3));
    matrix.set(1, 1, Rational(3));

    // НЕКВАДРАТНАЯ МАТРИЦА
   /* Matrix<2, 3, Rational> matrix;
    matrix.set(0, 0, Rational(1));
    matrix.set(0, 1, Rational(1));
    matrix.set(0, 2, Rational(1));
    matrix.set(1, 0, Rational(2));
    matrix.set(1, 1, Rational(2));
    matrix.set(1, 2, Rational(2));*/

    matrix.print();
    cout << '\n';

    // Вычисляем и выводим определитель матрицы
    Rational det = matrix.det();
    cout << "Определитель матрицы: " << det << '\n';

    unsigned ran = matrix.rank();
    cout << "Ранг матрицы: " << ran << '\n';


    Rational trace = matrix.trace();
    cout << "След матрицы: " << trace << '\n';

    cout << "Tранспонированная матрица:  " << '\n';
    matrix.transposed().print();


    //Обратная 
    Matrix<2, 2, Rational> obr = matrix.inverted(); 
    cout << "Обратная матрица:  " << '\n';
    obr.print();

    //обратимая
     cout << "Обратимая от данной:  " << '\n';
     obr.invert();
     obr.print();

     /*cout << '\n';

     cout << "первая строка нашей доп. матрицы: " << '\n';
     vector<Rational> firstRow = matrix.getRow(0);
     for (int i = 0; i < firstRow.size(); i++) {cout << firstRow[i] << " ";}
     cout << '\n';

     cout << "первый стролбец нашей доп. матрицы: " << '\n';
     vector<Rational> firstlineumn = matrix.getlineumn(0);
     for (int i = 0; i < firstlineumn.size(); i++) { cout << firstlineumn[i] << '\n'; }
     cout << '\n';

     cout << "смотрим значение: " << '\n';
     Rational value = matrix(0, 1);
     cout << value; cout << '\n';

     cout << "теперь меняем его на: " << '\n';
     matrix(0, 1) = Rational(5, 5);
     cout << Rational(5, 5) << '\n';

     cout << "выводим получившуюся матрицу: " << '\n';
     matrix.print();
     */


    return 0;
}