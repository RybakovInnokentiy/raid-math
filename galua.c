#include <stdio.h>
#include <stdlib.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdarg.h>

#define GALUA_MAX_DEGREE    16

uint32_t GF_POLY_PRIME[17] = { UINT32_MAX, 0x03, 0x07, 0x0B, 0x13, 0x25, 
                              0x43, 0x89, 0x11D, 0x211, 0x409, 0x805, 
                              0x1053, 0x201B, 0x4443, 0x8003, 0x1100B };
uint32_t *gf_pow2_table;
uint32_t *gf_pow2_inv_table;
uint32_t gf_max_possible_value;
uint32_t generator = 2;     // because we use 1 Q 

void galua_init_tables(uint32_t gf_degree) 
{
    uint32_t size_of_gf = pow(2, gf_degree);
    uint32_t prime_polynome = GF_POLY_PRIME[gf_degree];
    
    gf_max_possible_value = size_of_gf - 1; 
    gf_pow2_table = malloc((size_of_gf - 1) * sizeof(uint32_t));
    gf_pow2_inv_table = malloc(size_of_gf * sizeof(uint32_t));
    
    gf_pow2_table[0] = 1;
    gf_pow2_inv_table[0] = UINT32_MAX;

    for (uint32_t gf_cnt = 1; gf_cnt != size_of_gf; ++gf_cnt) {
        uint32_t gf_elem2_degree = gf_pow2_table[gf_cnt - 1] * 2;
        if (gf_elem2_degree & (1 << gf_degree)) {
            gf_elem2_degree ^= prime_polynome;
        } 
        gf_pow2_table[gf_cnt] = gf_elem2_degree;
        gf_pow2_inv_table[gf_elem2_degree] = gf_cnt;
    }

    gf_pow2_inv_table[1] = 0;
}

/* For galua calculations (+-/)*/
uint32_t galua_add(int n, ...) 
{
    uint32_t result = 0;
    va_list elem;
    va_start(elem, n);

    for (int arg_cnt = 0; arg_cnt != n; ++arg_cnt) {
        uint32_t a = va_arg(elem, uint32_t);
        if (a > gf_max_possible_value) {
            fprintf(stderr, "Neither of two operands cannot be more than %d!\n", gf_max_possible_value);
            assert(0);
        }
        result ^= a;
    }
    return result;
}

uint32_t galua_sub(int n, ...) 
{
    uint32_t result = 0;
    va_list elem;
    va_start(elem, n);

    for (int arg_cnt = 0; arg_cnt != n; ++arg_cnt) {
        uint32_t a = va_arg(elem, uint32_t);
        if (a > gf_max_possible_value) {
            fprintf(stderr, "Neither of two operands cannot be more than %d!\n", gf_max_possible_value);
            assert(0);
        }
        result ^= a;
    }
    return result;
}

uint32_t galua_mul(int n, ...) 
{
    uint32_t result_degree = 0;
    uint32_t zero_result = 0;
    va_list elem;
    va_start(elem, n);

    for (int arg_cnt = 0; arg_cnt != n; ++arg_cnt) {
        uint32_t a = va_arg(elem, uint32_t);
        if (a == 0) {
            return zero_result;
        }
        if (a > gf_max_possible_value) {
            fprintf(stderr, "Neither of two operands cannot be more than %d!\n", gf_max_possible_value);
            assert(0);
        }
        result_degree += gf_pow2_inv_table[a];
        result_degree = result_degree % gf_max_possible_value;
    }

    return gf_pow2_table[result_degree];
}

uint32_t galua_div(int n, ...) 
{
    va_list elem;
    va_start(elem, n);
    int result_pow = gf_pow2_inv_table[va_arg(elem, uint32_t)];

    for (int arg_cnt = 1; arg_cnt != n; ++arg_cnt) {
        uint32_t a = va_arg(elem, uint32_t);
        result_pow = result_pow - gf_pow2_inv_table[a];
 
        if (result_pow < 0)
            result_pow = gf_max_possible_value + result_pow;
        
    }
  
    return gf_pow2_table[result_pow];
}

void galua_print_tables(uint32_t gf_degree) 
{
    uint32_t size_of_gf = pow(2, gf_degree);
    for(uint32_t i = 0; i != size_of_gf; ++i) {
        printf("2^%d = %d in GF(%d)\n", i, gf_pow2_table[i], size_of_gf);
    }
    printf("============================\n");
    for(uint32_t i = 1; i != size_of_gf; ++i) {
        printf("%d in GF(%d) = 2^%d in dec\n", i, size_of_gf, gf_pow2_inv_table[i]);
    }
}

void galua_free_tables()
{
    free(gf_pow2_table);
    free(gf_pow2_inv_table);
}



int main(int argc, char* argv[]) {
    if(argc < 2){
        fprintf(stderr, "Enter degre if GF!\n");
        assert(0);
    }
    char *gf_degree_str = argv[1];
    uint32_t gf_degree = atoi(gf_degree_str);
    if(gf_degree > GALUA_MAX_DEGREE) {   
        fprintf(stderr, "Degree of GF can'not be more than %d!\n", GALUA_MAX_DEGREE);
        assert(0);
    }
    galua_init_tables(gf_degree);


    /* Emulate RAID6 data for subsequent recovery */
    uint32_t *src_stripe = malloc(11 * sizeof(uint32_t));   // |P|Q|D1|D2|D3|D4|D5|D6|
    src_stripe[0] = UINT32_MAX;
    src_stripe[1] = UINT32_MAX;

    src_stripe[2] = 115;
    src_stripe[3] = 115;
    src_stripe[4] = 115;
    src_stripe[5] = 115;
    src_stripe[6] = 115;
    src_stripe[7] = 115;

    galua_print_tables(gf_degree);

    /* Calculate P */
    src_stripe[0] = galua_add(6, src_stripe[2], src_stripe[3], src_stripe[4], src_stripe[5],  src_stripe[6],  src_stripe[7]);
    /* Calculate Q */
    src_stripe[1] = galua_add(6, galua_mul(2, gf_pow2_table[0], src_stripe[2]), galua_mul(2, gf_pow2_table[1], src_stripe[3]),
                                 galua_mul(2, gf_pow2_table[2], src_stripe[4]), galua_mul(2, gf_pow2_table[3], src_stripe[5]),
                                 galua_mul(2, gf_pow2_table[4], src_stripe[6]), galua_mul(2, gf_pow2_table[5], src_stripe[7]));

    /* Print source data */
    printf("\033[37mSource stripe: ");
    printf("\033[35m%d\t", src_stripe[0]);
    printf("\033[35m%d\t", src_stripe[1]);
    for (int i = 2; i != 8; ++i) {
        printf("\033[32m%d\t", src_stripe[i]);
    }
    printf("\n");

    /* Emulate data lost */
    src_stripe[4] = UINT32_MAX;
    src_stripe[7] = UINT32_MAX;

    printf("\033[37mSource stripe: ");
    printf("\033[35m%d\t", src_stripe[0]);
    printf("\033[35m%d\t", src_stripe[1]);
    for (int i = 2; i != 8; ++i) {
        if(src_stripe[i] == UINT32_MAX)
            printf("\033[31m%d\t", src_stripe[i]);
        else
            printf("\033[32m%d\t", src_stripe[i]);
    }
    printf("\n");

    /*Recover data*/
    uint32_t lost_a = 0, lost_b = 0;
    uint32_t p_parity_recover = src_stripe[0];
    uint32_t q_parity_recover = src_stripe[1];
    uint32_t coeff_recover = 0;
    for (int i = 2; i != 8; ++i) {
        if (src_stripe[i] != UINT32_MAX) {
            p_parity_recover ^= src_stripe[i];
            q_parity_recover ^= galua_mul(2, gf_pow2_table[i-2], src_stripe[i]);
        } else {
            uint32_t a = gf_pow2_table[i-2];
            coeff_recover ^= a;
        }  
    }

    lost_b = galua_div(2, galua_add(2, q_parity_recover, galua_mul(2, p_parity_recover, gf_pow2_table[2])), coeff_recover);
    lost_a = p_parity_recover ^ lost_b;

    printf("lost_a = %d\n", lost_a);
    printf("lost_b = %d\n", lost_b);
    printf("test = %d\n", galua_mul(2, 0, gf_pow2_table[2]));
    printf("res of multiply: %d\n", galua_mul(2, 's', gf_pow2_table[0]));
    printf("t + t = %d\n", galua_add(2, galua_mul(2, 't', gf_pow2_table[0]), galua_mul(2, 't', gf_pow2_table[1]))); 
    printf("s + s = %d\n", galua_add(2, galua_mul(2, 's', gf_pow2_table[0]), galua_mul(2, 's', gf_pow2_table[1]))); 
    printf("s + s = %d\n", galua_mul(2, 's', gf_pow2_table[0]) ^ galua_mul(2, 's', gf_pow2_table[1]) ^ galua_mul(2, 0, gf_pow2_table[2]) ^ galua_mul(2, 0, gf_pow2_table[3])); 
    printf("s + s = %d\n", galua_add(4, galua_mul(2, 's', gf_pow2_table[0]), galua_mul(2, 's', gf_pow2_table[1]), galua_mul(2, 0, gf_pow2_table[2]), galua_mul(2, 0, gf_pow2_table[3]))); 
    printf("s + s + s + s = %d\n", galua_add(4, galua_mul(2, 's', gf_pow2_table[0]), galua_mul(2, 's', gf_pow2_table[1]),
                                             galua_mul(2, 's', gf_pow2_table[2]), galua_mul(2, 's', gf_pow2_table[3])));
    printf("t + t + t + t = %d\n", galua_add(4, galua_mul(2, 't', gf_pow2_table[0]), galua_mul(2, 't', gf_pow2_table[1]),
                                             galua_mul(2, 't', gf_pow2_table[2]), galua_mul(2, 't', gf_pow2_table[3])));

    printf("test1 = %d\n", galua_add(4, galua_mul(2, 0x4A, gf_pow2_table[0]), galua_mul(2, 0x33, gf_pow2_table[1]),
                                             galua_mul(2, 0x4D, gf_pow2_table[2]), galua_mul(2, 0x64, gf_pow2_table[3])));
    galua_free_tables();

    return 0;
}

