#include <stdio.h>
#include <math.h>
#include "SUBK.C"

#define POINT_COUNT 20
#define LINK_COUNT 10

static double g_qmax = 5500.0;
static double g_work_x_min = 0.0;
static double g_work_x_max = 0.0;

void extf(double p[20][2], double vp[20][2], double ap[20][2],
          double t[10], double w[10], double e[10],
          int nexf, double fe[20][2])
{
    double stroke, x_begin, x_end;

    (void)ap;
    (void)t;
    (void)w;
    (void)e;

    fe[nexf][1] = 0.0;
    fe[nexf][2] = 0.0;

    if (nexf != 5)
    {
        return;
    }

    stroke = g_work_x_max - g_work_x_min;
    x_begin = g_work_x_min + 0.05 * stroke;
    x_end = g_work_x_max - 0.05 * stroke;

    /*
       The planer cuts only while the slider moves right.  The front and
       rear 0.05H parts of the working stroke are idle cutting distances.
    */
    if (vp[5][1] > 0.0 && p[5][1] >= x_begin && p[5][1] <= x_end)
    {
        fe[5][1] = -g_qmax;
    }
}

#include "SUBF.C"

static void clear_motion_arrays(double p[20][2], double vp[20][2],
                                double ap[20][2], double t[10],
                                double w[10], double e[10])
{
    int i;

    for (i = 0; i < POINT_COUNT; ++i)
    {
        p[i][1] = 0.0;
        p[i][2] = 0.0;
        vp[i][1] = 0.0;
        vp[i][2] = 0.0;
        ap[i][1] = 0.0;
        ap[i][2] = 0.0;
    }

    for (i = 0; i < LINK_COUNT; ++i)
    {
        t[i] = 0.0;
        w[i] = 0.0;
        e[i] = 0.0;
    }
}

static void clear_force_arrays(double fr[20][2], double fk[20][2],
                               double pk[10][2])
{
    int i;

    for (i = 0; i < POINT_COUNT; ++i)
    {
        fr[i][1] = 0.0;
        fr[i][2] = 0.0;
        fk[i][1] = 0.0;
        fk[i][2] = 0.0;
    }

    for (i = 0; i < LINK_COUNT; ++i)
    {
        pk[i][1] = 0.0;
        pk[i][2] = 0.0;
    }
}

static void set_mass_properties(void)
{
    int i;

    for (i = 0; i < LINK_COUNT; ++i)
    {
        sm[i] = 0.0;
        sj[i] = 0.0;
    }

    /*
       Program link-number mapping follows the new mechanism sketch:
       link 2 is the guide rod O2B, link 5 is the connecting/output slider group.
    */
    sm[2] = 22.0;
    sj[2] = 1.2;
    sm[5] = 60.0;
}

static void solve_kinematics(double theta_deg,
                             double p[20][2], double vp[20][2],
                             double ap[20][2], double t[10],
                             double wv[10], double e[10])
{
    const double l_o1o2 = 0.37000;
    const double l_o1a = 0.11077;
    const double l_o2b = 0.53445;
    const double l_bc = 0.13896;
    const double y_slider = 0.57890;
    const double n1_rpm = 56.0;
    double pi, dr;
    double r_rpr, vr_rpr, ar_rpr;
    double r_rrp, vr_rrp, ar_rrp;

    clear_motion_arrays(p, vp, ap, t, wv, e);

    pi = 4.0 * atan(1.0);
    dr = pi / 180.0;

    p[3][1] = 0.0;
    p[3][2] = 0.0;
    p[1][1] = 0.0;
    p[1][2] = l_o1o2;
    p[6][1] = 0.0;
    p[6][2] = y_slider;

    t[6] = 0.0;
    wv[6] = 0.0;
    e[6] = 0.0;

    t[1] = theta_deg * dr;
    wv[1] = 2.0 * pi * n1_rpm / 60.0;
    e[1] = 0.0;

    bark(1, 2, 1, l_o1a, 0.0, t, wv, e, p, vp, ap);

    rprk(1, 3, 2, 2, 3, 0.0,
         &r_rpr, &vr_rpr, &ar_rpr, t, wv, e, p, vp, ap);
    bark(3, 4, 2, l_o2b, 0.0, t, wv, e, p, vp, ap);
    rrpk(1, 4, 6, 5, 4, 5, 6, l_bc,
         &r_rrp, &vr_rrp, &ar_rrp, t, wv, e, p, vp, ap);

    /* Centres of mass used by SUBF.C and labelled in the new sketch. */
    bark(3, 7, 2, 0.5 * l_o2b, 0.0, t, wv, e, p, vp, ap);
    bark(4, 8, 4, 0.5 * l_bc, 0.0, t, wv, e, p, vp, ap);
}

static void find_work_stroke_limits(void)
{
    static double p[20][2], vp[20][2], ap[20][2];
    static double t[10], wv[10], e[10];
    double theta, x;
    int first;

    first = 1;
    for (theta = 0.0; theta <= 360.0001; theta += 0.1)
    {
        solve_kinematics(theta, p, vp, ap, t, wv, e);
        x = p[5][1];

        if (first)
        {
            g_work_x_min = x;
            g_work_x_max = x;
            first = 0;
        }
        else
        {
            if (x < g_work_x_min)
            {
                g_work_x_min = x;
            }
            if (x > g_work_x_max)
            {
                g_work_x_max = x;
            }
        }
    }
}

static double magnitude(double x, double y)
{
    return sqrt(x * x + y * y);
}

int main(void)
{
    static double p[20][2], vp[20][2], ap[20][2];
    static double t[10], wv[10], e[10];
    static double fr[20][2], fk[20][2], pk[10][2], fe[20][2];
    double theta_step_deg, theta_deg;
    double tb, tb_power, qx, fr1_mag, fr3_mag;
    double we_guide, we_slider;
    int i, step_count;
    FILE *txt, *csv;

    theta_step_deg = 10.0;
    step_count = (int)(360.0 / theta_step_deg);

    set_mass_properties();
    find_work_stroke_limits();

    txt = fopen("force_output.txt", "w");
    csv = fopen("force_output.csv", "w");
    if (txt == NULL || csv == NULL)
    {
        printf("Cannot open force output file.\n");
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

    printf("\nDynamic force analysis of the planer mechanism\n");
    printf("No theta1      FR1(N)      FR3(N)       TB(Nm)       Qx(N)\n");
    fprintf(txt, "\nDynamic force analysis of the planer mechanism\n");
    fprintf(txt, "No theta1      FR1(N)      FR3(N)       TB(Nm)       Qx(N)\n");
    fprintf(csv,
            "no,theta1_deg,x5_m,v5_m_s,Qx_N,"
            "FR1X,FR1Y,FR1,FR3X,FR3Y,FR3,TB,TB_power\n");

    for (i = 0; i <= step_count; ++i)
    {
        theta_deg = i * theta_step_deg;
        solve_kinematics(theta_deg, p, vp, ap, t, wv, e);
        clear_force_arrays(fr, fk, pk);

        /*
           Force-analysis order is opposite to kinematic order:
           RRP group -> RPR group -> active crank.
        */
        rrpf(4, 10, 5, 8, 5, 0, 5, 5, 4, 5, p, vp, ap, t, wv, e, fr);
        rprf(3, 2, 7, 2, 4, 0, 0, 2, 3, p, vp, ap, t, wv, e, fr, fk, pk);
        barf(1, 1, 2, 1, p, ap, e, fr, &tb);

        extf(p, vp, ap, t, wv, e, 5, fe);
        qx = fe[5][1];
        fr1_mag = magnitude(fr[1][1], fr[1][2]);
        fr3_mag = magnitude(fr[3][1], fr[3][2]);

        we_guide = -(ap[7][1] * vp[7][1] + (ap[7][2] + 9.81) * vp[7][2]) * sm[2]
                   - e[2] * wv[2] * sj[2];
        we_slider = -(ap[5][1] * vp[5][1] + (ap[5][2] + 9.81) * vp[5][2]) * sm[5]
                    + fe[5][1] * vp[5][1] + fe[5][2] * vp[5][2];
        tb_power = -(we_guide + we_slider) / wv[1];

        printf("%2d %7.1f %11.3f %11.3f %12.3f %11.1f\n",
               i + 1, theta_deg, fr1_mag, fr3_mag, tb, qx);
        fprintf(txt, "%2d %7.1f %11.3f %11.3f %12.3f %11.1f\n",
                i + 1, theta_deg, fr1_mag, fr3_mag, tb, qx);
        fprintf(csv,
                "%d,%.3f,%.8f,%.8f,%.3f,"
                "%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f\n",
                i + 1, theta_deg, p[5][1], vp[5][1], qx,
                fr[1][1], fr[1][2], fr1_mag,
                fr[3][1], fr[3][2], fr3_mag,
                tb, tb_power);
    }

    fclose(txt);
    fclose(csv);

    printf("\nWork-stroke x range: %.5f m to %.5f m\n",
           g_work_x_min, g_work_x_max);
    printf("Results written to force_output.txt and force_output.csv.\n");
    return 0;
}
