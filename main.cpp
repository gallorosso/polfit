#include <vector>
#include <fstream>
#include <array>
#include <iostream>
#include <stdlib.h>
#include <string>
#include <sstream>

// -------------------------------------------------------
// Auxiliary functions
// -------------------------------------------------------

double get_next_column(const double &AB_ilm1, const double &AB_ilm2, unsigned int j, unsigned int NP, unsigned int l)
{
    /**
     * @brief Implementation of equation (52).
     *
     *
     * @param AB_ilm1 The value of (A^j)[i][l-1] or (B^j)[i][l-1].
     * @param AB_ilm2 The value of (A^j)[i][l-2] or (B^j)[i][l-2].
     * @param j The polynomial index j.
     * @param NP Number of fitted points.
     * @param il_MAX Central axis of matrix.
     * @param i The current index `i`.
     * @param l The current index `l`.
     * @return The computed value of (A^j)[i][l] or (B^j)[i][l].
     */
    double denom = 1.0 / static_cast<double>(l * (NP - l));
    double EjL = -static_cast<double>(NP + 1 - l)*denom;
    double DjL = -static_cast<double>(j*(j + 1) + l)*denom - EjL*static_cast<double>((l << 1) - 1);
    EjL *= static_cast<double>(l - 1);
    return (DjL * AB_ilm1 + EjL * AB_ilm2);
}

double get_Aj_il(const double &Ailm1, const double &Ailm2, unsigned int j, unsigned int NP, unsigned int il_MAX, unsigned int i, unsigned int l)
{
    /**
     * @brief Computes the value of (A^j)[i][l] from (A^j)[i][l-1] and (A^j)[i][l-2].
     *
     * This function implements equation (52)
     * while checking if the given index corresponds
     * to a null element (A^j)[i][l], because of the symmetries (41-43).
     * (See also Figure 1 in the paper).
     *
     * @param Ailm1 The value of (A^j)[i][l-1].
     * @param Ailm2 The value of (A^j)[i][l-2].
     * @param j The polynomial index j.
     * @param NP Number of fitted points.
     * @param il_MAX Central axis of matrix.
     * @param i The current index `i`.
     * @param l The current index `l`.
     * @return The computed value of (A^j)[i][l].
     */
    if((NP & 1) && (j & 1))
    {
        if(i == il_MAX || l == il_MAX)
            return 0.0;
        else
            return get_next_column(Ailm1, Ailm2, j, NP, l);
    }
    else
        return get_next_column(Ailm1, Ailm2, j, NP, l);
}

double get_Bj_il(double Bilm1, double Bilm2, unsigned int j, unsigned int NP, unsigned int il_MAX, unsigned int i, unsigned int l)
{
    /**
     * @brief Computes the value of (B^j)[i][l] from (B^j)[i][l-1] and (B^j)[i][l-2].
     *
     * This function implements equation (52) while checking
     * if the given index corresponds
     * to a null element (B^j)[i][l], because of the symmetries (45, 46).
     * (See also Figure 4 in the paper).
     * 
     *
     * @param Bilm1 The value of (B^j)[i][l-1].
     * @param Bilm2 The value of (B^j)[i][l-2].
     * @param j The polynomial index j.
     * @param NP Number of fitted points.
     * @param il_MAX Central axis of matrix.
     * @param i The current index `i`.
     * @param l The current index `l`.
     * @return The computed value of (B^j)[i][l].
     */
    if(NP & 1)
    {
        if(j & 1)
        {
            if(l == il_MAX)
                return 0.0;
            else
                return get_next_column(Bilm1, Bilm2, j, NP, l);
        }
        else
        {
            if(i == il_MAX)
                return 0.0;
            else
                return get_next_column(Bilm1, Bilm2, j, NP, l);
        }
    }
    else
        return get_next_column(Bilm1, Bilm2, j, NP, l);
}

double get_A00(const unsigned int NP, unsigned int n)
{
    /**
    * @brief Return the (0,0) entry of matrix A_n (40).
    * 
    * This function returns the (0,0) entry of matrix A_n (40).
    * 
    * @param NP The total number of fitted points used in the computation.
    * @return The value of A[0][0].
    */

    double NPm1m2i = static_cast<double>(NP - 1);
    double A_0 = 1.0;
    double A_1 = 3.0*NPm1m2i / static_cast<double>(NP + 1);
    for(unsigned long jn = 2; jn <= n; jn++)
    {
        double com1 = static_cast<double>((NP + 1 - jn)*(jn - 1))/static_cast<double>((jn << 1) - 3);
        double com2 = static_cast<double>((jn << 1) + 1)/(jn*static_cast<double>(NP + jn));
        double A_2 = com2*(NPm1m2i*A_1 - com1*A_0);
        A_0 = A_1;
        A_1 = A_2;
    }

    return A_1 / static_cast<double>(NP);
}

void sum_over_Aj_Kahan(double *sum_0_N, const std::vector<double> &Aj, const unsigned int n)
{
    /**
    * @brief Perform the summations (40) and (43) over j.
    * 
    * This function performs the summations (40) and (43) over j.
    * via the Kahan summation algorithm.
    * 
    * @param sum_0_N The 2 values corresponding to A[i][l] and A[i][N-1-l] or A[N-1-i][l]
    * @param Aj Vector with the values to be added up.
    * @param n The polynomial index n.
    */
    double sign = -1.0;
    // Initialization with the value j=0.
    double sum0 = 1.0;
    double sumN = 1.0;
    double cal0 = 0.0;
    double calN = 0.0;
    for(unsigned long jn = 1; jn <= n; jn++)
    {
        double yB0 = Aj[jn] - cal0;
        double tB0 = sum0 + yB0;
        cal0 = (tB0 - sum0) - yB0;
        sum0 = tB0;
        double yBN = sign*Aj[jn] - calN;
        double tBN = sumN + yBN;
        calN = (tBN - sumN) - yBN;
        sumN = tBN;
        sign = -sign;
    }
    sum_0_N[0] = sum0;
    sum_0_N[1] = sumN;
}

void sum_over_Bj_Kahan(double *sum_0_N, const std::vector<double> &Bj, const unsigned int n)
{
    /**
    * @brief Perform the summations (44) over j.
    * 
    * This function performs the summations (44) over j.
    * via the Kahan summation algorithm.
    * 
    * @param sum_0_N The 2 values corresponding to B[i][l] and B[i][N-1-l]
    * @param Bj Vector with the values to be added up.
    * @param n The polynomial index n.
    */
    double sign = 1.0;
    // Initialization with the value j=0.
    double sum0 =  Bj[1];
    double sumN = -Bj[1];
    double cal0 = 0.0;
    double calN = 0.0;
    for(unsigned long jn = 2; jn <= n; jn++)
    {
        double yB0 = Bj[jn] - cal0;
        double tB0 = sum0 + yB0;
        cal0 = (tB0 - sum0) - yB0;
        sum0 = tB0;
        double yBN = sign*Bj[jn] - calN;
        double tBN = sumN + yBN;
        calN = (tBN - sumN) - yBN;
        sumN = tBN;
        sign = -sign;
    }
    sum_0_N[0] = sum0;
    sum_0_N[1] = sumN;
}

double sum_over_Aj_Kahan(const std::vector<double> &Aj, const unsigned int n)
{
    /**
    * @brief Perform the summations (40) over j.
    * 
    * This function performs the summations (40) over j
    * via the Kahan summation algorithm.
    * 
    * @param Aj Vector with the values to be added up.
    * @param n The polynomial index n.
    * @return The summed values corresponding to A[i][l]
    */
    // Initialization with the value j=0.
    double sum0 = 1.0;
    double cal0 = 0.0;
    for(unsigned long jn = 1; jn <= n; jn++)
    {
        // Kahan summation algorithm
        double yB0 = Aj[jn] - cal0;
        double tB0 = sum0 + yB0;
        cal0 = (tB0 - sum0) - yB0;
        sum0 = tB0;
    }
    return sum0;
}

double sum_over_Bj_edge_Kahan(const std::vector<double> &Bj, const unsigned int n)
{
    /**
    * @brief Perform the summations (44) over j.
    * 
    * This function performs the summations (44) over j
    * via the Kahan summation algorithm.
    * 
    * @param Bj Vector with the values to be added up.
    * @param n The polynomial index n.
    * @return The summed values corresponding to B[i][l]
    */
    // Initialization with the value j=0.
    double sum0 = Bj[1];
    double cal0 = 0.0;
    // From Eq. (46) the nonzero values are just for even j.
    for(unsigned long jn = 2; jn <= n; jn+=2)
    {
        // Kahan summation algorithm
        double yB0 = Bj[jn] - cal0;
        double tB0 = sum0 + yB0;
        cal0 = (tB0 - sum0) - yB0;
        sum0 = tB0;
    }
    return sum0;
}

// -------------------------------------------------------
// Auxiliary functions
// -------------------------------------------------------

void fillAil_Alg1(std::vector<double> &Ail, const unsigned int NP, const unsigned int n)
{
    /**
    * @brief Implementation of Algorithm 1 to compute matrix A[i][l] in eq. (40)
    * 
    * This function calculates the fitting matrices A[i][l] in eq. (40), following
    * the steps described as Algorithm 1. Because of symmetries (41-43), only one
    * triangle of A[i][l] is saved. The output is stored in the 1D vector Ail.
    * The flattening follows the order illustrated below for e.g. NP = 5.
    * 
    *           | 00 01 02 03 04 |   | 00 ** ** ** ** |
    *           | ** 05 06 07 ** |   | 01 05 ** ** ** |
    * A[i][l] = | ** ** 08 ** ** | = | 02 06 08 ** ** |
    *           | ** ** ** ** ** |   | 03 07 ** ** ** |
    *           | ** ** ** ** ** |   | 04 ** ** ** ** |
    * 
    * A[i][l] is computed as a sum of (A^j)[i][l] from 0 to n.
    * Because of the symmetries of (A^j)[i][l], the sum over j is
    * performed in pairs, equally distant from the vertical axis.
    * 
    * NOTE: For a better numerical stability, we compute NP*A[i][l]
    *       and divide by NP at the end of the procedure.
    * 
    * @param Ail Pointer to the array where the computed Ail coefficients will be stored.
    * @param NP The total number of fitted points used in the computation.
    * @param n The degree of the fitting polynomial.
    */
    
    // Quantities that we will use often.
    unsigned int NPm1 = NP - 1;
    unsigned int NPp1 = NP + 1;
    double oneOverNP = 1.0 / static_cast<double>(NP);
    double oneOverNPm1 = 1.0 / static_cast<double>(NPm1);
    double oneOverNPp1 = 1.0 / static_cast<double>(NPp1);
    
    // l-th term in recursive relation (52)
    // saved in the form of eq. (47):
    std::vector<double> A_1(n+1);
    // (l-1)-th term in recursive relation (52)
    // saved in the form of eq. (47):
    std::vector<double> A_0(n+1);
    // Vector to store the sums
    // A[i][l] and A[N-1-i][l]:
    double sum_values[2];
    
    // Those are never going to change:
    A_0[0] = 1.0;
    A_1[0] = 1.0;

    // Maximum value of i (and l) before the central axes:
    unsigned int il_MAX = ((NP >> 1) + (NP & 1)) - 1;

    for(unsigned int i = 0; i <= il_MAX; i++)
    {   
        double NPm1m2i = static_cast<double>(NPm1 - (i << 1));
        // Index from which we will start filling the 1-dimensional
        // vector Ail at a given row i:
        unsigned int idxA = i;
        // We decided to compute the left triangle of A[i][l], so it is simply i.
        // How many indices away the symmetric values is
        // (in this case, the bottom part of the left triangle):
        unsigned int dlta_idxA_symm = NPm1 - (i << 1);
        unsigned int dlta_idxA_lp1 = NPm1;
        // These values will be updated during the loop over l.

        for(unsigned int l = 0; l <= i; l++)
        {
            // ----------------------------------------------------
            // COMPUTATION OF THE n+1 TERMS (A^j)[i][l] at [i,l]
            // ----------------------------------------------------
            // The loop starts by computing the array (A^j)[i][l] (47)
            // of the corresponding column.
            if(l > 1)
            {   
                // From second column on, A_0 and A_1 have been filled
                // during the previous iterations and can be propagated:
                // (A^j)[i][l] from (A^j)[i][l-1] and (A^j)[i][l-2]
                //  
                // Sum starts at j = 1 because A_0[0] and A_1[0]
                // are the same for every (i, l).
                for(unsigned long jn = 1; jn <= n; jn++)
                {
                    double Atemp = get_Aj_il(A_1[jn], A_0[jn], jn, NP, il_MAX, i, l);
                    A_0[jn] = A_1[jn];
                    A_1[jn] = Atemp;
                }
            }
            else if(l > 0)
            {
                // COLUMN l == 1.
                // (A^j)[i][1] can be computed from (A^j)[i][0] and equation (51).
                for(unsigned long jn = 1; jn <= n; jn++)
                {
                    A_0[jn] = A_1[jn];
                    double com1 = 1.0 - static_cast<double>(jn*(jn + 1))*oneOverNPm1;
                    A_1[jn] = com1*A_1[jn];
                }
            }
            else
            {
                // COLUMN l == 0.
                // The starting value (A^j)[i][0] is given by equations (48, 49).
                A_1[1] = 3.0*NPm1m2i*oneOverNPp1;
                for(unsigned long jn = 2; jn <= n; jn++)
                {
                    double com1 = static_cast<double>((NPp1 - jn)*(jn - 1))/static_cast<double>((jn << 1) - 3);
                    double com2 = static_cast<double>((jn << 1) + 1)/(jn*static_cast<double>(NP + jn));
                    A_1[jn] = com2*(NPm1m2i*A_1[jn - 1] - com1*A_1[jn - 2]);
                }
            }

            // ----------------------------------------------------
            // SUMMATION OF ELEMENTS AND RECORDING IN THE ARRAY.
            // ----------------------------------------------------
            // We fill the current element as:
            // A[i][l] = Sum_j (A^j)[i][l]
            // But also:
            // A[NP - i - 1][l] = Sum_j (-1)^j (A^j)[i][l]

            if((NP & 1) && i == il_MAX)
            {
                // If NP is odd and i = i_max there's no 
                // value symmetric w.r.t.
                // the vertical axis to be computed.
                // Feed the value to the vector:
                Ail[idxA] = oneOverNP*sum_over_Aj_Kahan(A_1, n);
                // Update the index to be filled next.
                idxA += dlta_idxA_lp1;
                // Update the corresponding symmetric value.
                dlta_idxA_lp1 -= 2;
            }
            else
            {
                sum_over_Aj_Kahan(sum_values, A_1, n);
                Ail[idxA] = sum_values[0]*oneOverNP;
                Ail[idxA+dlta_idxA_symm] = sum_values[1]*oneOverNP;
                // Update the index to be filled next.
                idxA += dlta_idxA_lp1;
                // Update the corresponding symmetric value.
                dlta_idxA_lp1 -= 2;
            }
        } // end for over columns l
    } // end for over rows i
}

void fillAil_Alg2(std::vector<double> &Ail, const unsigned int NP, const unsigned int n)
{
    /**
    * @brief Implementation of Algorithm 1 to compute matrix A[i][l] in eq. (40)
    * 
    * This function calculates the fitting matrices A[i][l] in eq. (40), following
    * the steps described as Algorithm 1. Because of symmetries (41-43), only one
    * triangle of A[i][l] is saved. The output is stored in the 1D vector Ail.
    * The flattening follows the order illustrated below for e.g. NP = 5.
    * 
    *           | 00 01 02 03 04 |   | 00 ** ** ** ** |
    *           | ** 05 06 07 ** |   | 01 05 ** ** ** |
    * A[i][l] = | ** ** 08 ** ** | = | 02 06 08 ** ** |
    *           | ** ** ** ** ** |   | 03 07 ** ** ** |
    *           | ** ** ** ** ** |   | 04 ** ** ** ** |
    * 
    * A[i][l] is computed as a sum of (A^j)[i][l] from 0 to n.
    * Because of the symmetries of (A^j)[i][l], the sum over j is
    * performed in pairs, equally distant from the vertical axis.
    * 
    * NOTE: For a better numerical stability, we compute NP*A[i][l]
    *       and divide by NP at the end of the procedure.
    * 
    * @param Ail Pointer to the array where the computed Ail coefficients will be stored.
    * @param NP The total number of fitted points used in the computation.
    * @param n The degree of the fitting polynomial.
    */

    // Maximum value of i (and l) before the central axes.
    unsigned int il_MAX = ((NP >> 1) + (NP & 1)) - 1;
    // Quantities that we will use often.
    bool is_NP_odd = (NP & 1) != 0;
    unsigned int NPp1 = NP + 1;
    unsigned int NPm1 = NP - 1;
    double one_over_NP = 1.0 / NP;
    double one_over_NPp1 = 1.0 / (NP + 1);
    double one_over_NPm1 = 1.0 / (NP - 1);

    // Circular buffer to store the two values to start
    // the recursive relation (52) for each new row i:
    const std::size_t m = static_cast<std::size_t>(n) + 1;
    std::vector<double> buffer(5 * m, 0.0);

    auto buf = [&](std::size_t row, std::size_t col) -> double& {
        return buffer[row * m + col];
    };
    // Current index for the buffer:
    unsigned int id_buff = 3;
    // Vector to store the sums
    // A[i][l] and A[N-1-i][l]:
    double sum_values[2];
    // Loop over the rows.
    for(unsigned int i = 0; i <= il_MAX; i++)
    {   
        // For any new row, the values to be read/written
        // shift by 2 positions in the buffer.
        id_buff = (id_buff + 2) % 5;
        // Manual correction for the edge cases.
        if(i == 1 || i == il_MAX)
            id_buff = (id_buff + 1) % 5;

        // How many indices away the symmetric values is
        // (in this case, the bottom part of the left triangle):
        // Index of A[i][l] that needs to be filled at any new i.
        // Index from which we will start filling the 1-dimensional
        // vector Ail at a given i:
        unsigned int idxA = i * (NPp1 - i);
        // How many indexes away the symmetric values is.
        unsigned int dlta_idxA_symm = NP - 1 - (i << 1);
        // These values will be updated during the loop over l.

        // l-th term in recursive relation (52)
        // saved in the form of eq. (47):
        std::vector<double> A_1(m);
        // (l-1)-th term in recursive relation (52)
        // saved in the form of eq. (47):
        std::vector<double> A_0(m);

        // ----------------------------------------------------
        // FILLING THE STARTERS OF RECURSIVE RELATION (49)
        // ----------------------------------------------------
        if(i > 1)
        {
            // From row 2 on, values A_0 and A_1
            // are simply read from the buffer.
            unsigned int id_buff1 = (id_buff + 1) % 5;
            for (unsigned int j = 0; j <= n; ++j) 
            {
                A_0[j] = buf(id_buff, j);
                A_1[j] = buf(id_buff1, j);
            }
            id_buff = (id_buff1 + 2) % 5;
        }
        else if(i > 0)
        {
            // ROW i == 1, It means filling starting at column l == 1.
            // The (l-1)-th term A_0 in the recursive relation (49)
            // is read from the buffer and used to compute A_1 via eq. (51).

            // The 0-th values are never going to change:
            A_0[0] = 1.0;
            A_1[0] = 1.0;

            // While the elements of A_1 are computed
            // the summation over j is performed and
            // values A[1][1] and A[1][N-2] are updated.

            for (unsigned int j = 1; j <= n; ++j) 
            {
                // Read A_0 from buffer; compute A_1:
                A_0[j] = buf(id_buff, j);
                A_1[j] = (1.0 - j*(j + 1)*one_over_NPm1) * A_0[j];
            }
            // Perform summation over A_1:
            sum_over_Aj_Kahan(sum_values, A_1, n);
            // Write the matrix elements:
            Ail[idxA] = (sum_values[0] * one_over_NP);
            Ail[idxA + dlta_idxA_symm] = (sum_values[1] * one_over_NP);
            // Update the index o be written next:
            idxA++;
            dlta_idxA_symm -= 2;
            // Update the index for the buffer:
            id_buff = (id_buff + 2) % 5;
        }
        else
        {
            // ROW i == 0. Filling starting at l == 0.
            // The first two terms in the recursive relation
            // (52) are fed to A_0 and A_1.
            // j == 0:
            A_0[0] = 1.0;
            A_1[0] = 1.0;
            // j == 1:
            A_0[1] = 3.0 * NPm1 * one_over_NPp1;
            A_1[1] = (1.0 - 2.0 * one_over_NPm1) * A_0[1];
            // Start filling the buffer (to be read later):
            buf(id_buff, 0) = 1.0;
            buf(id_buff, 1) = A_1[1];
            // For j > 1:
            for(unsigned int j = 2; j <= n; j++)
            {
                double dummyA0 = static_cast<double>((NPp1 - j)*(j - 1))/((j << 1) - 3);
                double dummyA1 = static_cast<double>((j << 1) + 1)/static_cast<double>((NP + j)*j);
                dummyA0 = dummyA1 * (NPm1 * A_0[j - 1] - dummyA0 * A_0[j - 2]);
                dummyA1 = (1.0 - j*(j+1)*one_over_NPm1) * dummyA0;
                // Fill A_0 and A_1:
                A_0[j] = dummyA0;
                A_1[j] = dummyA1;
                // Fill the buffer:
                buf(id_buff, j) = dummyA1;
            }
            id_buff = (id_buff + 1) % 5;
            sum_over_Aj_Kahan(sum_values, A_0, n);
            // Fill the elements from A_0 to Ail:
            Ail[idxA] = (sum_values[0] * one_over_NP);
            Ail[idxA+dlta_idxA_symm] = (sum_values[1] * one_over_NP);
            idxA++;
            dlta_idxA_symm -= 2;
            sum_over_Aj_Kahan(sum_values, A_1, n);
            // Fill the elements from A_1 to Ail:
            Ail[idxA] = (sum_values[0] * one_over_NP);
            Ail[idxA+dlta_idxA_symm] = (sum_values[1] * one_over_NP);
            idxA++;
            dlta_idxA_symm -= 2;
        }

        // Now the first two terms are ready.
        // We start swiping the row from l = i, unless i = 0 or 1.
        for(unsigned int l = (i > 1) ? i : 2; l <= il_MAX; l++)
        {
            bool need_buffer_saving = (l == (i + 1) || l == (i + 2));
            for(unsigned long jn = 1; jn <= n; jn++)
            {   
                // Get the next column from recursive relation (52):
                double Atemp = get_Aj_il(A_1[jn], A_0[jn], jn, NP, il_MAX, i, l);
                // Update A_0[j] and A_1[j] accordingly:
                A_0[jn] = A_1[jn];
                A_1[jn] = Atemp;
                if(need_buffer_saving)
                    buf(id_buff, jn) = Atemp;
            }
            // If buffer has been written, move the index:
            if(need_buffer_saving)
                id_buff = (id_buff + 1) % 5;
            
            // Perform sum (40) over new elements.
            if(l < il_MAX || !is_NP_odd)
            {
                sum_over_Aj_Kahan(sum_values, A_1, n);
                // Fill the elements to Ail:
                Ail[idxA] = (sum_values[0] * one_over_NP);
                Ail[idxA+dlta_idxA_symm] = (sum_values[1] * one_over_NP);
                // Update indices:
                idxA++;
                dlta_idxA_symm -= 2;
            }
            else
                Ail[idxA] = one_over_NP * sum_over_Aj_Kahan(A_1, n);
                // Last column for that i -- idxA doesn't need update.
        }
    } // end for over rows i
}

void fillBil(std::vector<double> &Bil, const unsigned int NP, const unsigned int n)
{
    /**
    * @brief Algorithm to compute matrix B[i][l] in eq. (44)
    * 
    * This function calculates the first derivative of the fitting matrix
    * A[i][l], i.e. B[i][l], as defined in in eq. (44). The conceptual steps
    * described in Section III-c are followed. Because of symmetries (46),
    * only the upper part of B[i][l] is saved. The output is stored in the
    * 1D vector Bil. The flattening follows the order illustrated below for
    * e.g. NP = 5.
    * 
    *           | 00 01 02 03 04 |
    *           | 05 06 07 08 09 |
    * B[i][l] = | 10 11 12 13 14 |
    *           | ** ** ** ** ** |
    *           | ** ** ** ** ** |
    * 
    * B[i][l] is computed as a sum of (B^j)[i][l] from 0 to n. Because of
    * the simmetries, the sum is performed in pairs, equally distant from
    * the vertical axis.
    * 
    * NOTE: For a better numerical stability, we compute NP*B[i][l]
    *       and divide by NP at the end.
    * 
    * @param Bil Pointer to the array where the computed Bil coefficients will be stored.
    * @param NP The total number of fitted points used in the computation.
    * @param n The degree of the fitting polynomial.
    * 
    * NOTE: n is referred to the degree of Ail. Thus, n = 4
    *       corresponds to a polynomial of degree n = 3.
    */

    // Quantities that we will use often.
    unsigned int NPm1 = NP - 1;
    unsigned int NPp1 = NP + 1;
    double oneOverNP = 1.0 / static_cast<double>(NP);
    double oneOverNPm1 = 1.0 / static_cast<double>(NPm1);
    double oneOverNPp1 = 1.0 / static_cast<double>(NPp1);
    
    // l-th term in recursive relation (52)
    // saved in the form of eq. (47):
    std::vector<double> B_1(n+1);
    // (l-1)-th term in recursive relation (52)
    // saved in the form of eq. (47):
    std::vector<double> B_0(n+1);
    // Value of A[i][0] (for a given j) needed
    // by equation (54):
    std::vector<double> A_i0(n+1);
    
    // Those are never going to change.
    A_i0[0] = 1.0;
    B_0[0] = 0.0;
    B_1[0] = 0.0;

    // Maximum value of i (and l) before the central axes.
    unsigned int il_MAX = ((NP >> 1) + (NP & 1)) - 1;

    double sum_values[2];

    for(unsigned int i = 0; i <= il_MAX; i++)
    {   
        // Because i <= il_MAX, NPm1 - (i << 1) is always >= 0.
        double NPm1m2i = static_cast<double>(NPm1 - (i << 1));
        // Index from which we will start filling the
        // 1-dimensional vector Bil at a given row i:
        unsigned int idxB = i*NP;
        // How many indexes away the symmetric values is:
        unsigned int dlta_idxB_symm = NPm1;

        for(unsigned int l = 0; l <= il_MAX; l++)
        {
            // ----------------------------------------------------
            // COMPUTATION OF THE n+1 TERMS (B^j)[i][l] at [i,l]
            // ----------------------------------------------------
            // The loop starts by computing the array (B^j)[i][l]
            // of the corresponding column.
            if(l > 1)
            {   
                // Here, we can apply equation (49) to get (B^j)[i][l]
                // from (B^j)[i][l-1] and (B^j)[i][l-2]
                //  
                // Sum starts at j = 1 because B_1[0]
                // are the same for every (i, l).
                for(unsigned long jn = 1; jn <= n; jn++)
                {
                    double Btemp = get_Bj_il(B_1[jn], B_0[jn], jn, NP, il_MAX, i, l);
                    B_0[jn] = B_1[jn];
                    B_1[jn] = Btemp;
                }
            }
            else if(l > 0)
            {
                // COLUMN l == 1.
                // (B^j)[i][1] can be computed from (B^j)[i][0] and eq. (55).
                B_0[1] = B_1[1];
                B_1[1] = B_1[1]*static_cast<double>(NP - 3)*oneOverNPm1;
                for(unsigned long jn = 2; jn <= n; jn++)
                {
                    B_0[jn] = B_1[jn];
                    double com1 = 1.0 - static_cast<double>(jn*(jn + 1))*oneOverNPm1;
                    B_1[jn] = com1*B_1[jn];
                }
            }
            else
            {
                // COLUMN l == 0.
                // The starting value (B^j)[i][0] is given by equations (53, 54).
                // Note that, here, the value of A[i][0] is also needed.
                A_i0[1] = 3.0*NPm1m2i*oneOverNPp1;
                B_1[1] = -6.0*oneOverNPp1;
                for(unsigned long jn = 2; jn <= n; jn++)
                {
                    double com1 = static_cast<double>((NPp1 - jn)*(jn - 1))/static_cast<double>((jn << 1) - 3);
                    double com2 = static_cast<double>((jn << 1) + 1)/(jn*static_cast<double>(NP + jn));
                    A_i0[jn] = com2*(NPm1m2i*A_i0[jn - 1] - com1*A_i0[jn - 2]);
                    B_1[jn] = com2*(NPm1m2i*B_1[jn - 1] - com1*B_1[jn - 2] - 2.0*A_i0[jn - 1]);
                }
            }

            // ----------------------------------------------------
            // SUMMATION OF ELEMENTS AND RECORDING IN THE ARRAY.
            // ----------------------------------------------------
            // We fill the current element as:
            // B[i][l] = Sum_j (B^j)[i][l]
            // and:
            // B[i][NP - 1 - l] = Sum_j (-1)^j (B^j)[i][l]

            if((NP & 1) && l == il_MAX)
            {
                // If NP is odd and l = l_max there's no 
                // value symmetric w.r.t.
                // the vertical axis to be computed.
                Bil[idxB] = oneOverNP*sum_over_Bj_edge_Kahan(B_1, n);
            }
            else
            {
                sum_over_Bj_Kahan(sum_values, B_1, n);
                Bil[idxB] = sum_values[0]*oneOverNP;
                Bil[idxB+dlta_idxB_symm] = sum_values[1]*oneOverNP;
                // Updates the index to be filled.
                idxB++;
                // Updates the corresponding symmetric index.
                dlta_idxB_symm -= 2;
            }

        } // end for over columns l
    } // end for over rows i
}

void getFittedFi(const unsigned long NP,
                     const double* Ail,
                     const double* yi,
                     double* fi)
{
    /**
     * @brief Applies the fitting matrix A_n to the input data yi using
     *        its compact representation and symmetry properties.
     *
     * The matrix A_n is not stored as a full NP x NP matrix, but in a
     * compact form that exploits its bisymmetric structure.
     *
     * This function implicitly reconstructs the necessary rows of A_n
     * and computes:
     *
     *     fi = A_n * yi
     *
     * without ever expanding the full matrix in memory.
     *
     * Strategy:
     * - only the independent (half) rows of the matrix are processed;
     * - for each compact row ii, two dot products are accumulated:
     *     - sum_left  = row ii ⋅ yi
     *     - sum_right = symmetric row (NP-1-ii) ⋅ yi
     * - when NP is odd, the central row has no distinct symmetric
     *   counterpart and is computed only once.
     *
     * @param NP   Total number of fitting points.
     * @param Ail  Compact representation of the matrix A_n.
     * @param yi   Input data vector.
     * @param fi   Output vector: fitted values.
     */
    const bool is_odd = (NP & 1UL) != 0;
    const unsigned long NPm1 = NP - 1;

    // Number of rows actually stored in compact form:
    // half of the matrix, including the central row if NP is odd.
    const unsigned long num_rows = (NP >> 1) + (is_odd ? 1UL : 0UL);

    // Index of the last compact row.
    // If NP is odd, this corresponds to the central row.
    const unsigned long last_compact_row = num_rows - 1;

    // Loop over the compact rows.
    for (unsigned long ii = 0; ii < num_rows; ++ii)
    {
        // idAil points to the current element in the compact storage
        // corresponding to column ll.
        unsigned long idAil = ii;

        // lm marks the transition point where index traversal
        // changes direction due to symmetry.
        const unsigned long lm = NPm1 - ii;

        double sum_left  = 0.0;
        double sum_right = 0.0;

        // Iterate over all columns of the full matrix row.
        for (unsigned long ll = 0; ll < NP; ++ll)
        {
            // Matrix coefficient reconstructed from compact storage.
            const double a = Ail[idAil];

            // Dot product with row ii.
            sum_left += a * yi[ll];

            // Dot product with the symmetric row NP-1-ii.
            // Skip if this is the central row in the odd-NP case.
            if (ii < last_compact_row || !is_odd)
            {
                sum_right += a * yi[NPm1 - ll];
            }

            // Update index in compact storage.
            //
            // The full row is reconstructed by traversing three regions:
            // 1) ll < ii        : descending part of the compact triangle;
            // 2) ii ≤ ll < lm   : linear progression;
            // 3) ll ≥ lm        : ascending part due to symmetry.
            //
            // This avoids building the full NP x NP matrix explicitly.
            if (ll < ii)
            {
                idAil += (NPm1 - (ll << 1));
            }
            else if (ll >= lm)
            {
                idAil -= (3 + (ll << 1) - NP);
            }
            else
            {
                ++idAil;
            }
        }

        // Store result for row ii.
        fi[ii] = sum_left;

        // Store result for the symmetric row.
        if (ii < last_compact_row || !is_odd)
        {
            fi[NPm1 - ii] = sum_right;
        }
    }
}

void getFittedFiDiff(const unsigned long NP,
                     const double dx,
                     const double* Bil,
                     const double* yi,
                     double* fi)
{
    /**
     * @brief Applies the differentiation matrix B_n to the input data yi
     *        using its compact row-wise representation and anti-centrosymmetry.
     *
     * The matrix B_n is not stored as a full NP x NP matrix. Instead, only its
     * independent top half is stored, row by row, with each stored row containing
     * all NP columns.
     *
     * This function computes:
     *
     *     D[fi] = B_n * yi / dx
     *
     * without reconstructing the missing lower half of the matrix in memory.
     *
     * Strategy:
     * - only the independent top rows of B_n are explicitly processed;
     * - for each stored row ii, two dot products are accumulated:
     *     - sum_top    = row ii ⋅ yi
     *     - sum_bottom = row (NP-1-ii) ⋅ yi
     * - the second one is recovered from the anti-centrosymmetry of B_n:
     *
     *     B[N-1-i][N-1-l] = -B[i][l]
     *
     *   which implies:
     *
     *     B[N-1-i][l] = -B[i][N-1-l].
     *
     * - when NP is odd, the central row has no distinct symmetric counterpart
     *   and is therefore computed only once.
     *
     * @param NP   Total number of fitting points.
     * @param Bil  Compact row-wise storage of B_n (top half only).
     * @param yi   Input data vector.
     * @param fi   Output vector: derivative-fit values.
     */
    const bool is_odd = (NP & 1UL) != 0;
    const unsigned long NPm1 = NP - 1;

    // Number of rows actually stored in compact form:
    // the top half of the matrix, including the central row if NP is odd.
    const unsigned long num_rows = (NP >> 1) + (is_odd ? 1UL : 0UL);

    // Index of the last compact row.
    // If NP is odd, this corresponds to the central row.
    const unsigned long last_compact_row = num_rows - 1;

    // Loop over the stored top rows.
    for (unsigned long ii = 0; ii < num_rows; ++ii)
    {
        // Starting offset of row ii in compact storage.
        const unsigned long row_offset = ii * NP;

        double sum_top = 0.0;
        double sum_bottom = 0.0;

        // Iterate over all columns of the stored row.
        for (unsigned long ll = 0; ll < NP; ++ll)
        {
            // Matrix coefficient from the compact storage.
            const double b = Bil[row_offset + ll];

            // Dot product with the explicitly stored row ii.
            sum_top += b * yi[ll];

            // Dot product with the symmetric bottom row NP-1-ii.
            //
            // From anti-centrosymmetry:
            //   B[N-1-i][l] = -B[i][N-1-l]
            //
            // Therefore:
            //   sum_l B[N-1-i][l] * yi[l]
            // = - sum_l B[i][l] * yi[N-1-l]
            //
            // Skip this accumulation if this is the central row in the odd-NP case.
            if (ii < last_compact_row || !is_odd)
            {
                sum_bottom -= b * yi[NPm1 - ll];
            }
        }

        // Store result for the top row ii.
        fi[ii] = sum_top / dx;

        // Store result for the symmetric bottom row.
        // If NP is odd and this is the central row, there is no distinct
        // counterpart to be written.
        if (ii < last_compact_row || !is_odd)
        {
            fi[NPm1 - ii] = sum_bottom / dx;
        }
    }
}

void run_example()
{
    const unsigned int NP = 30;
    const unsigned int n = 8;

    const double x0 = 0.0;
    const double x1 = 2.0 * 3.14159265358979323846;
    const double dx = (x1 - x0) / static_cast<double>(NP - 1);

    std::vector<double> xi(NP);
    std::vector<double> yi(NP);

    // Simple smooth signal + small deterministic perturbation.
    for (unsigned int i = 0; i < NP; ++i)
    {
        xi[i] = x0 + i * dx;
        yi[i] = std::sin(xi[i]) + 0.08 * std::cos(7.0 * xi[i]);
    }

    std::vector<double> fi(NP, 0.0);
    std::vector<double> dfi(NP, 0.0);

    const unsigned long NPr = (NP >> 1) + 1;
    const unsigned long NPc = NPr - 1 + (NP & 1);
    const unsigned long aptr = NPc * NPr;
    const unsigned long bptr = ((NP >> 1) + (NP & 1)) * NP;

    std::vector<double> Ail(aptr);
    fillAil_Alg1(Ail, NP, n);

    std::vector<double> Bil(bptr);
    fillBil(Bil, NP, n);

    getFittedFi(NP, Ail.data(), yi.data(), fi.data());
    getFittedFiDiff(NP, dx, Bil.data(), yi.data(), dfi.data());

    std::cout << "\nExample: local polynomial smoothing and differentiation\n";
    std::cout << "NP = " << NP << ", degree = " << n << ", dx = " << dx << "\n\n";

    std::cout << std::setw(12) << "x"
              << std::setw(16) << "y input"
              << std::setw(16) << "fitted"
              << std::setw(16) << "derivative"
              << "\n";

    std::cout << std::string(60, '-') << "\n";

    for (unsigned int i = 0; i < NP; ++i)
    {
        std::cout << std::setw(12) << xi[i]
                  << std::setw(16) << yi[i]
                  << std::setw(16) << fi[i]
                  << std::setw(16) << dfi[i]
                  << "\n";
    }
}