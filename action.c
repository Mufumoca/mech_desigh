#include <stdio.h>
#include <math.h>
#include "SUBK.C"

#define POINT_COUNT 20
#define LINK_COUNT 10

int main(void)
{
    static double p[POINT_COUNT][2], vp[POINT_COUNT][2], ap[POINT_COUNT][2];
    static double t[LINK_COUNT], w[LINK_COUNT], e[LINK_COUNT];
    double l_o1o2, l_o1a, l_o2b, l_bc, y_slider;
    double pi, deg_to_rad, theta_step_deg, n1_rpm;
    double r_rpr, vr_rpr, ar_rpr;
    double r_rrp, vr_rrp, ar_rrp;
    double theta_deg, s5, v5, a5;
    int i, step_count;
    FILE *txt, *csv;

    /*
       Motion analysis uses SUBK.C.
       SUBF.C is the force-analysis package and uses the motion results later.

       Internal point/link numbering:
       point 1: O1, point 2: crank end A
       point 3: O2
       point 4: point B on the guide rod
       point 5: point C on the planer tool slider, i.e. link 5 output point
       point 6: one reference point on the horizontal slider guide
    */

    /* Design result for topic 10, converted to metres. */
    l_o1o2 = 0.37000;
    l_o1a = 0.11077;
    l_o2b = 0.53445;
    l_bc = 0.13896;
    y_slider = 0.57890;
    n1_rpm = 56.0;

    pi = 4.0 * atan(1.0);
    deg_to_rad = pi / 180.0;
    theta_step_deg = 10.0;
    step_count = (int)(360.0 / theta_step_deg);

    /* Fixed points and the horizontal guide direction. */
    p[3][1] = 0.0;
    p[3][2] = 0.0;
    p[1][1] = 0.0;
    p[1][2] = l_o1o2;
    p[6][1] = 0.0;
    p[6][2] = y_slider;
    t[6] = 0.0;
    w[6] = 0.0;
    e[6] = 0.0;

    /* The driving crank rotates uniformly. */
    w[1] = 2.0 * pi * n1_rpm / 60.0;
    e[1] = 0.0;

    txt = fopen("action_output.txt", "w");
    csv = fopen("action_output.csv", "w");
    if (txt == NULL || csv == NULL)
    {
        printf("Cannot open output file.\n");
        if (txt != NULL)
        {
            fclose(txt);
        }
        if (csv != NULL)
        {
            fclose(csv);
        }
        return 1;
    }

    printf("\nKinematic analysis of link 5 slider\n");
    printf("No    theta1(deg)       S5(m)       V5(m/s)     A5(m/s^2)\n");
    fprintf(txt, "\nKinematic analysis of link 5 slider\n");
    fprintf(txt, "No    theta1(deg)       S5(m)       V5(m/s)     A5(m/s^2)\n");
    fprintf(csv, "no,theta1_deg,s5_m,v5_m_s,a5_m_s2\n");

    for (i = 0; i <= step_count; ++i)
    {
        theta_deg = i * theta_step_deg;
        t[1] = theta_deg * deg_to_rad;

        /* Crank O1-A. */
        bark(1, 2, 1, l_o1a, 0.0, t, w, e, p, vp, ap);

        /* Guide rod group O2-A. r1 = 0 because point A lies on the guide. */
        rprk(1, 3, 2, 2, 3, 0.0,
             &r_rpr, &vr_rpr, &ar_rpr, t, w, e, p, vp, ap);

        /* Point B on the guide rod. */
        bark(3, 4, 2, l_o2b, 0.0, t, w, e, p, vp, ap);

        /* Connecting rod B-C and horizontal output slider C. */
        rrpk(1, 4, 6, 5, 4, 5, 6, l_bc,
             &r_rrp, &vr_rrp, &ar_rrp, t, w, e, p, vp, ap);

        /* Link 5 is the planer tool slider; point 5 is its output point. */
        s5 = p[5][1];
        v5 = vp[5][1];
        a5 = ap[5][1];

        printf("%2d    %10.3f  %12.5f  %12.5f  %12.5f\n",
               i + 1, theta_deg, s5, v5, a5);
        fprintf(txt, "%2d    %10.3f  %12.5f  %12.5f  %12.5f\n",
                i + 1, theta_deg, s5, v5, a5);
        fprintf(csv, "%d,%.3f,%.8f,%.8f,%.8f\n",
                i + 1, theta_deg, s5, v5, a5);
    }

    fclose(txt);
    fclose(csv);

    printf("\nResults written to action_output.txt and action_output.csv.\n");
    return 0;
}
