// Test-size evaluator of the matrix contraction. W and T are powers of two.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
using Wide=__uint128_t;
#ifdef SMALL
constexpr U p=67, r=73;
#else
constexpr U p=9223372037854778803ULL, r=9223372043186831161ULL;
#endif
constexpr int width=WIDTH, leaf=LEAF, dim=1296;
U muls=0,adds=0;
struct F {
    U z=0;
    F()=default;
    F(U x):z(x) {}
    F operator+(F y) const {++adds; return z>=p-y.z?z-(p-y.z):z+y.z;}
    F operator-(F y) const {++adds; return z>=y.z?z-y.z:p-(y.z-z);}
    F operator*(F y) const {
        ++muls;
        if constexpr (p==67) return (z*y.z)%p;
        else return (U)(Wide(z)*y.z%p);
    }
};
F inv(F x){
    assert(x.z);
    F a=x;
    for(int b=62-__builtin_clzll(p-2);b>=0;--b){
        a=a*a;
        if(((p-2)>>b)&1)a=a*x;
    }
    return a;
}
using V=array<F,3>;
using S=array<F,6>;
struct Row{V x,d; S v,w;};
struct Term{int i,j; F c;};
array<vector<Term>,3> K;
array<U,4> A,B;
Row origin,seed;
F half,theta,htheta;
template<bool D> void lift(Row &q){
    int t=0;
    for(int a=0;a<3;++a)for(int b=a;b<3;++b,++t){
        q.v[t]=q.x[a]*q.x[b];
        if constexpr(D){
            F z=q.x[a]*q.d[b];
            q.w[t]=z+(a==b?z:q.x[b]*q.d[a]);
        }
    }
}
V pairK(const S &a,const S &b){
    V out;
    for(int i=0;i<3;++i){
        bool first=true;
        for(auto t:K[i]){
            F z=t.c*a[t.i]*b[t.j];
            out[i]=first?z:out[i]+z;
            first=false;
        }
    }
    return out;
}
template<bool D> Row lookup(U d){
    Row u=origin,v=seed;
    for(int k=63-__builtin_clzll(r-1);k>=0;--k){
        bool bit=((d>>k)&1);
        const auto &s=bit?v:u;
        Row even,odd;
        even.x=pairK(s.v,s.v);
        odd.x=pairK(u.v,v.v);
        for(F &q:odd.x)q=q*theta;
        if constexpr(D){
            even.d=pairK(s.w,s.v);
            auto a=pairK(u.w,v.v),b=pairK(u.v,v.w);
            for(int e=0;e<3;++e)odd.d[e]=(a[e]+b[e])*htheta;
        }
        lift<D>(even);lift<D>(odd);
        u=bit?odd:even;
        v=bit?even:odd;
    }
    return u;
}
struct Map {
    array<S,3> mat;
    array<array<bool,6>,3> flag{};
    void build(const S &b){
        for(int i=0;i<3;++i)for(auto t:K[i]){
            F z=t.c*b[t.j];
            auto &w=mat[i][t.i];
            w=flag[i][t.i]?w+z:z;
            flag[i][t.i]=true;
        }
    }
    V operator()(const S &v) const{
        V result;
        for(int i=0;i<3;++i){
            bool first=true;
            for(int j=0;j<6;++j)if(flag[i][j]){
                F q=mat[i][j]*v[j];
                result[i]=first?q:result[i]+q;
                first=false;
            }
        }
        return result;
    }
};
using Rows=array<Row,4>;
struct Shift{array<Map,4> m,d;};
Shift shiftmap(const array<U,4>& a){
    Shift s;
    for(int i=0;i<4;++i){
        auto x=lookup<true>(a[i]);
        s.m[i].build(x.v);s.d[i].build(x.w);
    }
    return s;
}
template<bool D> Rows advance(const Rows& old,const Rows& cur,const Shift& step){
    array<F,4> z;
    z[0]=old[0].x[2];
    for(int i=1;i<4;++i)z[i]=z[i-1]*old[i].x[2];
    F h=inv(z[3]);
    for(int i=3;i>0;--i){z[i]=h*z[i-1]; h=h*old[i].x[2];}
    z[0]=h;
    Rows out;
    for(int i=0;i<4;++i){
        auto x=step.m[i](cur[i].v);
        for(int j=0;j<3;++j)out[i].x[j]=x[j]*z[i];
        if constexpr(D){
            auto y=step.m[i](cur[i].w),u=step.d[i](cur[i].v);
            F t=z[i]*half;
            for(int j=0;j<3;++j)out[i].d[j]=(y[j]+u[j])*t;
        }
        lift<D>(out[i]);
    }
    return out;
}
U modadd(U a,U b){return a>=r-b?a-(r-b):a+b;}
U prodmod(U a,U b){return U(Wide(a)*b%r);}
void invert_line(vector<F>& x){
    vector<F> z(x.size());
    z[0]=x[0];
    for(size_t i=1;i<z.size();++i)z[i]=z[i-1]*x[i];
    F h=inv(z.back());
    for(int i=int(x.size())-1;i>0;--i){
        F t=z[i-1]*h;h=h*x[i];x[i]=t;
    }
    x[0]=h;
}
using Block=array<F,width*width>;
Block correction(const Shift& sa){
    Block R;
    for(int y=0;y<width;++y){
        vector<F> ci(width);
        Rows prev,cur;
        for(int x=0;x<width;++x){
            Rows next;
            if(x<2)for(int i=0;i<4;++i)
                next[i]=lookup<false>(modadd(x?A[i]:0,prodmod(r-B[i],y)));
            else next=advance<false>(prev,cur,sa);
            ci[x]=next[0].x[2]*next[1].x[2]*next[2].x[2]*next[3].x[2];
            prev=cur;cur=next;
        }
        invert_line(ci);
        for(int x=0;x<width;++x)R[x*width+y]=ci[x];
    }
    return R;
}
template<int W> using Mat=array<F,W*W>;
template<int W> Mat<W> winograd(const Mat<W>& a,const Mat<W>& b){
    Mat<W> c;
    if constexpr(W==leaf){
        for(int i=0;i<W;++i)for(int j=0;j<W;++j){
            F s=a[W*i]*b[j];
            for(int k=1;k<W;++k)s=s+a[W*i+k]*b[W*k+j];
            c[W*i+j]=s;
        }
    }else{
        constexpr int h=W/2;
        Mat<h> a11,a12,a22,b11,b21,b22,s1,s2,s3,s4,t1,t2,t3,t4;
        for(int i=0;i<h;++i)for(int j=0;j<h;++j){
            int k=i*h+j,l=i*W+j;
            a11[k]=a[l];a12[k]=a[l+h];a22[k]=a[l+h*W+h];
            b11[k]=b[l];b21[k]=b[l+h*W];b22[k]=b[l+h*W+h];
            s1[k]=a[l+h*W]+a22[k];s2[k]=s1[k]-a11[k];
            s3[k]=a11[k]-a[l+h*W];s4[k]=a12[k]-s2[k];
            t1[k]=b[l+h]-b11[k];t2[k]=b22[k]-t1[k];
            t3[k]=b22[k]-b[l+h];t4[k]=t2[k]-b21[k];
        }
        const auto p1=winograd<h>(a11,b11),p2=winograd<h>(a12,b21);
        const auto p3=winograd<h>(s4,b22),p4=winograd<h>(a22,t4);
        const auto p5=winograd<h>(s1,t1),p6=winograd<h>(s2,t2),p7=winograd<h>(s3,t3);
        for(int i=0;i<h;++i)for(int j=0;j<h;++j){
            int k=i*h+j,l=i*W+j;
            F u=p1[k]+p6[k],v=u+p7[k],w=u+p5[k];
            c[l]=p1[k]+p2[k];c[l+h]=w+p3[k];c[l+h*W]=v-p4[k];c[l+h*W+h]=v+p5[k];
        }
    }
    return c;
}
using Tensor=array<F,dim>;
Tensor tensor(const Rows& row){
    array<F,36> l,h;
    for(int i=0;i<6;++i)for(int j=0;j<6;++j){
        l[i+6*j]=row[0].v[i]*row[1].v[j];
        h[i+6*j]=row[2].v[i]*row[3].v[j];
    }
    Tensor v;
    for(int i=0;i<36;++i)for(int j=0;j<36;++j)v[i+36*j]=l[i]*h[j];
    return v;
}
using Out=array<F,405>;
void contract(const Rows& row,const Tensor& wk,bool backwards,Out& out){
    // Each mode transforms 6 entries into 3. Index 0 varies fastest.
    array<Tensor,5> a,b;
    a[0]=wk;
    int lo=1,hi=216;
    for(int k=0;k<4;++k){
        Map base,tangent;
        base.build(row[k].v);tangent.build(row[k].w);
        for(int block=(backwards&&k==3?1:0);block<=k+1;++block){
            bool insert=block==k+1;
            const Map& mat=insert?tangent:base;
            const auto& from=a[insert?0:block];
            for(int j=0;j<hi;++j)for(int t=0;t<lo;++t){
                S v;
                for(int z=0;z<6;++z)v[z]=from[t+lo*(z+6*j)];
                auto x=mat(v);
                for(int z=0;z<3;++z)b[block][t+lo*(z+3*j)]=x[z];
            }
        }
        swap(a,b);
        lo*=3;hi/=6;
    }
    for(int ch=backwards;ch<=4;++ch)for(int i=0;i<81;++i)
        out[81*ch+i]=out[81*ch+i]+a[ch][i];
}
struct Segment{U first;int len;vector<int> bins;};
struct Tile{vector<Rows> left,right;Out value;};
Tile build(const Segment& a,const Segment& b,const Shift& sa,const Shift& sb){
    Tile tile;
    tile.left.resize(a.len);tile.right.resize(b.len);
    for(int k=0;k<4;++k){
        U t=modadd(prodmod(A[k],a.first),prodmod(B[k],b.first));
        t=t%2?t/2+r/2+1:t/2;
        tile.left[0][k]=tile.right[0][k]=lookup<true>(t);
        if(a.len>1)tile.left[1][k]=lookup<true>(modadd(t,A[k]));
        if(b.len>1)tile.right[1][k]=lookup<true>(modadd(t,B[k]));
    }
    for(int x=2;x<a.len;++x)tile.left[x]=advance<true>(tile.left[x-2],tile.left[x-1],sa);
    for(int y=2;y<b.len;++y)tile.right[y]=advance<true>(tile.right[y-2],tile.right[y-1],sb);
    return tile;
}
void apply(vector<Tile>& tiles,const Block& R,bool backwards){
    int n=tiles.size(),cols=dim*n;
    vector<Tensor> features(width*n),response(width*n);
    for(int i=0;i<n;++i){
        const auto& v=backwards?tiles[i].left:tiles[i].right;
        for(int j=0;j<int(v.size());++j)features[i*width+j]=tensor(v[j]);
    }
    for(int shift=0;shift<cols;shift+=width){
        Block block{};
        for(int col=0;col<width && col+shift<cols;++col){
            int t=(col+shift)/dim, alpha=(col+shift)%dim;
            for(int i=0;i<width;++i)
                block[i*width+col]=features[width*t+i][alpha];
        }
        auto z=winograd<width>(R,block);
        for(int col=0;col<width && col+shift<cols;++col){
            int t=(col+shift)/dim, alpha=(col+shift)%dim;
            for(int i=0;i<width;++i)
                response[width*t+i][alpha]=z[i*width+col];
        }
    }
    for(int i=0;i<n;++i){
        auto& v=backwards?tiles[i].right:tiles[i].left;
        for(int j=0;j<int(v.size());++j)
            contract(v[j],response[i*width+j],backwards,tiles[i].value);
    }
}
int main(){
    ios::sync_with_stdio(false);
    for(int i=0;i<4;++i)cin>>A[i]>>B[i];
    for(auto &x:seed.x)cin>>x.z;
    for(auto &d:seed.d)cin>>d.z;
    for(auto& row:K){
        int count;cin>>count;
        row.resize(count);for(auto& t:row)cin>>t.i>>t.j>>t.c.z;
    }
    int n,batch;cin>>n>>batch;
    vector<Segment> pieces(n);
    for(auto& seg:pieces){
        int m;cin>>seg.first>>seg.len>>m;
        assert(seg.len>0 && seg.len<=width);
        seg.bins.resize(m);for(int& label:seg.bins)cin>>label;
    }
    assert(cin);
    origin.x[2]=1;origin.d[1]=1;
    lift<true>(origin);lift<true>(seed);
    half=inv(F(1)+F(1));theta=inv(seed.x[2]);htheta=half*theta;
    auto sa=shiftmap(A),sb=shiftmap(B);
    auto R=correction(sa);
    Block Rt;
    for(int i=0;i<width;++i)for(int j=0;j<width;++j)Rt[i*width+j]=R[j*width+i];
    map<pair<int,int>,Out> H;
    for(int q=0;q<n*n;q+=batch){
        int cnt=min(batch,n*n-q);
        vector<Tile> blocks;
        for(int t=q;t<q+cnt;++t)
            blocks.push_back(build(pieces[t/n],pieces[t%n],sa,sb));
        apply(blocks,R,false);apply(blocks,Rt,true);
        for(int i=0;i<cnt;++i){
            int t=q+i;
            for(int l:pieces[t/n].bins)for(int m:pieces[t%n].bins){
                Out& dst=H[{l,m}];
                for(int a=0;a<405;++a)dst[a]=dst[a]+blocks[i].value[a];
            }
        }
    }
    for(auto& ent:H){
        for(int a=81;a<405;++a)ent.second[a]=ent.second[a]*half;
        cout<<ent.first.first<<" "<<ent.first.second;
        for(auto x:ent.second)cout<<" "<<x.z;
        cout<<"\n";
    }
    cerr<<muls<<" "<<adds<<"\n";
}
