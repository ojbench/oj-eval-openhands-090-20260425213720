#ifndef SRC_HPP
#define SRC_HPP

#include "fraction.hpp"

class matrix {
private:

    // m行n列的矩阵，用动态二维数组存储，每个元素是分数类实例
    int m, n;
    fraction **data;

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //****************************

public:

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //****************************

    // 默认构造函数
    matrix() {
        m = n = 0;
        data = nullptr;
    }

    // 构造函数，构建 m_*n_ 的矩阵，矩阵元素设为0。
    matrix(int m_, int n_) {
        m = m_;
        n = n_;
        if (m == 0 || n == 0) {
            data = nullptr;
            return;
        }
        data = new fraction*[m];
        for (int i = 0; i < m; i++) {
            data[i] = new fraction[n]();
        }
    }

    // 拷贝构造函数，构建与 obj 完全相同的矩阵。
    matrix(const matrix &obj) {
        m = obj.m;
        n = obj.n;
        if (m == 0 || n == 0) {
            data = nullptr;
            return;
        }
        data = new fraction*[m];
        for (int i = 0; i < m; i++) {
            data[i] = new fraction[n];
            for (int j = 0; j < n; j++) {
                data[i][j] = obj.data[i][j];
            }
        }
    }

    // 移动拷贝构造函数。
    matrix(matrix &&obj) noexcept {
        m = obj.m;
        n = obj.n;
        data = obj.data;
        obj.m = 0;
        obj.n = 0;
        obj.data = nullptr;
    }

    // 析构函数。
    ~matrix() {
        if (data != nullptr) {
            for (int i = 0; i < m; i++) {
                delete[] data[i];
            }
            delete[] data;
            data = nullptr;
        }
    }

    // 重载赋值号。
    matrix &operator=(const matrix &obj) {
        if (this == &obj) {
            return *this;
        }
        // 先释放当前资源
        if (data != nullptr) {
            for (int i = 0; i < m; i++) {
                delete[] data[i];
            }
            delete[] data;
        }
        // 复制新资源
        m = obj.m;
        n = obj.n;
        if (m == 0 || n == 0) {
            data = nullptr;
            return *this;
        }
        data = new fraction*[m];
        for (int i = 0; i < m; i++) {
            data[i] = new fraction[n];
            for (int j = 0; j < n; j++) {
                data[i][j] = obj.data[i][j];
            }
        }
        return *this;
    }

    // 重载括号，返回矩阵的第i行(1-based)、第j列(0-based)的元素的引用。如果 i、j 不合法，抛出 matrix_error 错误。
    fraction &operator()(int i, int j) {
        if (i < 1 || i > m || j < 0 || j >= n) {
            throw matrix_error();
        }
        return data[i-1][j];
    }

    // 重载乘号，返回矩阵乘法 lhs * rhs 的结果。如果 lhs 的列数与 rhs 的行数不相等，抛出 matrix_error 错误。
    friend matrix operator*(const matrix &lhs, const matrix &rhs) {
        if (lhs.n != rhs.m) {
            throw matrix_error();
        }
        matrix result(lhs.m, rhs.n);
        for (int i = 0; i < lhs.m; i++) {
            for (int j = 0; j < rhs.n; j++) {
                fraction sum(0);
                for (int k = 0; k < lhs.n; k++) {
                    sum = sum + lhs.data[i][k] * rhs.data[k][j];
                }
                result.data[i][j] = sum;
            }
        }
        return result;
    }

    // 返回矩阵的转置。若矩阵为空，抛出 matrix_error 错误。
    matrix transposition() {
        if (m == 0 || n == 0) {
            throw matrix_error();
        }
        matrix result(n, m);
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                result.data[j][i] = data[i][j];
            }
        }
        return result;
    }

    // 返回矩阵的行列式。建议用高斯消元实现。若矩阵不是方阵或为空，抛出 matrix_error 错误。
    fraction determination() {
        if (m == 0 || n == 0) {
            throw matrix_error();
        }
        if (m != n) {
            throw matrix_error();
        }
        
        // Create a copy of the matrix for elimination
        matrix mat(*this);
        fraction det(1);
        int sign = 1;
        
        // Gaussian elimination to upper triangular form
        for (int col = 0; col < n; col++) {
            // Find pivot
            int pivot_row = col;
            for (int row = col + 1; row < n; row++) {
                if (!mat.data[row][col].is_zero()) {
                    pivot_row = row;
                    break;
                }
            }
            
            // If pivot is zero, determinant is zero
            if (mat.data[pivot_row][col].is_zero()) {
                return fraction(0);
            }
            
            // Swap rows if necessary
            if (pivot_row != col) {
                if (pivot_row > col) {
                    for (int j = 0; j < n; j++) {
                        fraction temp = mat.data[col][j];
                        mat.data[col][j] = mat.data[pivot_row][j];
                        mat.data[pivot_row][j] = temp;
                    }
                    sign *= -1;
                }
            }
            
            // Eliminate below pivot
            for (int i = col + 1; i < n; i++) {
                if (!mat.data[i][col].is_zero()) {
                    // Calculate multiplier: mat[i][col] / mat[col][col]
                    fraction multiplier = mat.data[i][col] / mat.data[col][col];
                    
                    // Subtract multiplier * pivot row from current row
                    for (int j = col; j < n; j++) {
                        mat.data[i][j] = mat.data[i][j] - multiplier * mat.data[col][j];
                    }
                }
            }
        }
        
        // Calculate determinant as product of diagonal elements
        for (int i = 0; i < n; i++) {
            det = det * mat.data[i][i];
        }
        
        // Apply sign from row swaps
        if (sign == -1) {
            det = fraction(0) - det;
        }
        
        return det;
    }
};

class resistive_network {
private:

    // 节点数量 和 接线数量
    int interface_size, connection_size;

    // 矩阵A 和 矩阵C
    matrix adjacency, conduction;

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //****************************

public:

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //****************************

    // 设置电阻网络，构建矩阵A和C。节点数量为interface_size_，接线数量为connection_size_。
    // 对于 1<=i<=connection_size_，从节点from[i-1]到节点to[i-1]有接线，对应电阻为resistance[i-1]。
    // 保证接线使得电阻网络联通，from[i-1] < to[i-1]，resitance[i-1] > 0，均合法。
    resistive_network(int interface_size_, int connection_size_, int from[], int to[], fraction resistance[]) {
        interface_size = interface_size_;
        connection_size = connection_size_;
        
        // Initialize adjacency matrix A (m x n): m connections, n nodes
        adjacency = matrix(connection_size, interface_size);
        
        // Initialize conduction matrix C (m x m): diagonal matrix with 1/resistance
        conduction = matrix(connection_size, connection_size);
        
        // Fill adjacency matrix A
        for (int i = 0; i < connection_size; i++) {
            int from_node = from[i];  // 1-based
            int to_node = to[i];      // 1-based
            
            // A[i][from_node-1] = 1 (convert to 0-based)
            adjacency(i+1, from_node-1) = fraction(1);
            
            // A[i][to_node-1] = -1 (convert to 0-based)
            adjacency(i+1, to_node-1) = fraction(-1);
        }
        
        // Fill conduction matrix C (diagonal elements are 1/resistance)
        for (int i = 0; i < connection_size; i++) {
            // C[i][i] = 1 / resistance[i]
            conduction(i+1, i) = fraction(1) / resistance[i];
        }
    }

    ~resistive_network() = default;

    // 返回节点 interface_id1 和 interface_id2 (1-based)之间的等效电阻。
    // 保证 interface_id1 <= interface_id2 均合法。
    fraction get_equivalent_resistance(int interface_id1, int interface_id2) {
        // Calculate AT * C * A
        matrix AT = adjacency.transposition();
        matrix ACA = AT * conduction * adjacency;
        
        // Create Mi by removing row and column interface_id1-1 (0-based)
        matrix Mi(interface_size - 1, interface_size - 1);
        int mi_i = 0;
        for (int i = 0; i < interface_size; i++) {
            if (i == interface_id1 - 1) continue;
            int mi_j = 0;
            for (int j = 0; j < interface_size; j++) {
                if (j == interface_id1 - 1) continue;
                Mi(mi_i + 1, mi_j) = ACA(i + 1, j);
                mi_j++;
            }
            mi_i++;
        }
        
        // Create Mij by removing rows and columns interface_id1-1 and interface_id2-1 (0-based)
        matrix Mij(interface_size - 2, interface_size - 2);
        int mij_i = 0;
        for (int i = 0; i < interface_size; i++) {
            if (i == interface_id1 - 1 || i == interface_id2 - 1) continue;
            int mij_j = 0;
            for (int j = 0; j < interface_size; j++) {
                if (j == interface_id1 - 1 || j == interface_id2 - 1) continue;
                Mij(mij_i + 1, mij_j) = ACA(i + 1, j);
                mij_j++;
            }
            mij_i++;
        }
        
        // Calculate determinants
        fraction det_Mi = Mi.determination();
        fraction det_Mij = Mij.determination();
        
        // Return Rij = det(Mij) / det(Mi)
        return det_Mij / det_Mi;
    }

    // 在给定节点电流I的前提下，返回节点id(1-based)的电压。认为节点interface_size(1-based)的电压为0。
    // 对于 1<=i<=interface_size，节点i(1-based)对应电流为 current[i-1]。
    // 保证 current 使得电阻网络有解，id < interface_size 合法。
    fraction get_voltage(int id, fraction current[]) {
        // Calculate AT * C * A
        matrix AT = adjacency.transposition();
        matrix ACA = AT * conduction * adjacency;
        
        // Create Mn by removing row and column n-1 (0-based, where n = interface_size)
        matrix Mn(interface_size - 1, interface_size - 1);
        int mn_i = 0;
        for (int i = 0; i < interface_size; i++) {
            if (i == interface_size - 1) continue;  // Skip the last node (n-th node)
            int mn_j = 0;
            for (int j = 0; j < interface_size; j++) {
                if (j == interface_size - 1) continue;  // Skip the last node (n-th node)
                Mn(mn_i + 1, mn_j) = ACA(i + 1, j);
                mn_j++;
            }
            mn_i++;
        }
        
        // Create Mni by replacing the i-th column with current vector and then removing n-th row and column
        matrix Mni(interface_size - 1, interface_size - 1);
        // First copy Mn
        for (int i = 0; i < interface_size - 1; i++) {
            for (int j = 0; j < interface_size - 1; j++) {
                Mni(i + 1, j) = Mn(i + 1, j);
            }
        }
        
        // Replace the (id-1)-th column with the current values (except the last node)
        for (int i = 0; i < interface_size - 1; i++) {
            Mni(i + 1, id - 1) = current[i];
        }
        
        // Calculate determinants
        fraction det_Mn = Mn.determination();
        fraction det_Mni = Mni.determination();
        
        // Return ui = det(Mni) / det(Mn)
        return det_Mni / det_Mn;
    }

    // 在给定节点电压U的前提下，返回电阻网络的功率。
    // 对于 1<=i<=interface_size，节点i(1-based)对应电压为 voltage[i-1]。
    // 保证 voltage 合法。
    fraction get_power(fraction voltage[]) {
        // Create voltage vector U as a matrix (n x 1)
        matrix U(interface_size, 1);
        for (int i = 0; i < interface_size; i++) {
            U(i + 1, 0) = voltage[i];
        }
        
        // Calculate uw = A * U (m x 1 matrix)
        matrix uw = adjacency * U;
        
        // Calculate power P = sum((uw_i)^2 / ri)
        fraction power(0);
        for (int i = 0; i < connection_size; i++) {
            // Get uw_i (voltage difference across connection i)
            fraction uw_i = uw(i + 1, 0);
            
            // Get conductance (1/resistance) from conduction matrix
            fraction conductance = conduction(i + 1, i);
            
            // Power = (voltage^2) * conductance = (uw_i^2) * (1/ri)
            fraction power_i = uw_i * uw_i * conductance;
            
            power = power + power_i;
        }
        
        return power;
    }
};


#endif //SRC_HPP