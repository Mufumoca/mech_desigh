#include "stdio.h"
#include "math.h"
#include "SUBK.C"

int main(void)
{
    static double p[20][2], vp[20][2], ap[20][2];
    static double t[10], w[10], e[10];
    static int ic;

    /*
       单位：m、rad、s。
       点号按新机构图编号：
       1-2：主动曲柄杆组，用 bark() 求点 2 的运动参数；
       3-2：RPR 杆组，求导杆/滑块组的运动参数；
       4-6-5：RRP 杆组，其中点 5 为最终输出滑块点，点 6 为水平导轨参考点。
    */
    double l13, l12, l34, l45, h_guide;
    double pi, dr, del;
    double r_rpr, vr_rpr, ar_rpr;
    double r_rrp, vr_rrp, ar_rrp;
    double n1;
    int i;
    FILE *fp;

    /* 机构主要尺寸。 */
    l13 = 0.37000;   
    l12 = 0.11077;   /* 曲柄长度，表中近似写成 0.110 */
    l34 = 0.53445;   /* 点 3 到杆 2 上点 4 的距离 */
    l45 = 0.13896;   /* 连杆 4-5 长度，表中近似写成 0.139 */
    h_guide = 0.57890;   /* 水平导轨相对点 3 的高度 */

    pi = 4.0 * atan(1.0);
    dr = pi / 180.0;

    /*
       建立坐标系：
       取点 3 为坐标原点；
       点 1 位于点 3 正上方，距离为 l13；
       导轨 6 为水平导轨，所以其位置角 t[6] = 0。
    */
    p[3][1] = 0.0;
    p[3][2] = 0.0;
    p[1][1] = 0.0;
    p[1][2] = l13;
    p[6][1] = 0.0;
    p[6][2] = h_guide;

    t[6] = 0.0;
    w[6] = 0.0;
    e[6] = 0.0;

    /* 主动曲柄转速取设计数据中的 56 r/min。 */
    n1 = 56.0;
    w[1] = -2.0 * pi * n1 / 60.0;
    e[1] = 0.0;

    del = 10.0;      /* 主动曲柄每转过 10 度计算一次 */
    ic = (int)(360.0 / del);

    printf("\n      Kinematic Parameters of Output Slider Point 5\n");
    printf("No        THETA1          X5          V5          A5\n");
    printf("             deg           m         m/s       m/s/s\n");

    if ((fp = fopen("file01.txt", "w")) == NULL)
    {
        printf("Can't open file01.txt.\n");
        return -1;
    }

    fprintf(fp, "\n      Kinematic Parameters of Output Slider Point 5\n");
    fprintf(fp, "No        THETA1          X5          V5          A5\n");
    fprintf(fp, "             deg           m         m/s       m/s/s\n");

    for (i = 0; i <= ic; i++)
    {
        t[1] = -i * del * dr;

        /* 杆组 1：调用 bark()，由点 1 和曲柄 1 求点 2 的位置、速度、加速度。 */
        bark(1, 2, 1, l12, 0.0, t, w, e, p, vp, ap);



        /* 杆组 2：RPR 杆组，m=1，n1=3，n2=2，k1=2，k2=3，r1=0。 */
        rprk(1, 3, 2, 2, 3, 0.0, &r_rpr, &vr_rpr, &ar_rpr, t, w, e, p, vp, ap);

        /*
           点 4 位于杆 2 上，是第三个 RRP 杆组的已知点 n1。
           因此先从点 3 沿构件 k=2 调用 bark()，求出点 4 的运动参数。
        */
        bark(3, 4, 2, l34, 0.0, t, w, e, p, vp, ap);

        /* 杆组 3：RRP 杆组，m=1，n1=4，n2=6，n3=5，最终求输出滑块点 5。 */
        rrpk(1, 4, 6, 5, 4, 5, 6, l45, &r_rrp, &vr_rrp, &ar_rrp, t, w, e, p, vp, ap);

        printf("%2d  %12.3f%12.5f%12.5f%12.5f\n",
               i + 1, -t[1] / dr, p[5][1], vp[5][1], ap[5][1]);
        fprintf(fp, "%2d  %12.3f%12.5f%12.5f%12.5f\n",
                i + 1, -t[1] / dr, p[5][1], vp[5][1], ap[5][1]);
    }

    fclose(fp);
    return 0;
}
